#include "XFXFilter.hpp"
#include "types.h"
#include "simd.h"
#include "circular.h"
#include "oversample.h"
#include "vcf.h"

#define NUM_MODES 36
#define NUM_CHANNELS 16

struct FrequencyParamQuantity : ParamQuantity {
	float getDisplayValue() override {
		if (!module) return Quantity::getDisplayValue();
		return 2*powf(10, 1 + 3*getSmoothValue());
	}

	void setDisplayValue(float displayValue) override {
		if (!module) return;
		float v = (log10(displayValue/2.f) - 1.f)/3.f;
		setValue(v);
	}
};

struct SettingsData {
	int mode;
};

struct XFXFilterModule : Module {
	enum ParamIds {
		DRIVE_PARAM,
		DRIVE_TRIM_PARAM,
		FREQUENCY_PARAM,
		FREQUENCY_TRIM_PARAM,
		RESONANCE_PARAM,
		RESONANCE_TRIM_PARAM,
		MIX_PARAM,
		NUM_PARAMS
	};
	enum InputIds {
		DRIVE_INPUT,
		FREQUENCY_INPUT,
		RESONANCE_INPUT,
		MODE_INPUT,
		MIX_INPUT,
		IN1_INPUT,
		IN2_INPUT,
		NUM_INPUTS
	};
	enum OutputIds {
		OUT1_OUTPUT,
		OUT2_OUTPUT,
		NUM_OUTPUTS
	};
	enum LightIds {
		NUM_LIGHTS
	};

	float filter_frequency_with_mod_prev[NUM_CHANNELS];
	float filter_frequency_with_mod_value[NUM_CHANNELS];

	int mode_with_mod;
	int mode_with_mod_prev;
	int mode_with_mod_prev_cf;

	vcf_t *vcf[NUM_CHANNELS];
	vcf_t *vcf_prev[NUM_CHANNELS];

	float cross_fade_increment;
	float cross_fade_counter[NUM_CHANNELS];
	bool cross_fade[NUM_CHANNELS];

	SettingsData settings;

	XFXFilterModule() {
		config(NUM_PARAMS, NUM_INPUTS, NUM_OUTPUTS, NUM_LIGHTS);

		// min, max, default, name, units, base, mult, offset
		configParam(DRIVE_PARAM, 0.f, 1.f, 0.f, "Drive", "%", 0.f, 100.f, 0.f);
		configParam(DRIVE_TRIM_PARAM, 0.f, 1.f, 0.5f, "Drive Input Amount", "%", 0.f, 200.f, -100.f);
		configParam<FrequencyParamQuantity>(FREQUENCY_PARAM, 0.f, 1.f, 0.25f, "Frequency", " Hz", 10.f, 2.f, 0.f);
		configParam(FREQUENCY_TRIM_PARAM, 0.f, 1.f, 0.5f, "Frequency Input Amount", "%", 0.f, 200.f, -100.f);
		configParam(RESONANCE_PARAM, 0.f, 1.f, 0.f, "Resonance", "%", 0.f, 100.f, 0.f);
		configParam(RESONANCE_TRIM_PARAM, 0.f, 1.f, 0.5f, "Resonance Input Amount", "%", 0.f, 200.f, -100.f);
		configParam(MIX_PARAM, 0.f, 1.f, 1.f, "Mix", "%", 0.f, 100.f, 0.f);

		settings.mode = 1;
		mode_with_mod = 1;
		mode_with_mod_prev = 1;
		mode_with_mod_prev_cf = 1;

		for (int c = 0; c < NUM_CHANNELS; c++) {
			filter_frequency_with_mod_prev[c] = -1.0;
			filter_frequency_with_mod_value[c] = 2000;
			vcf[c] = new vcf_t();
			vcf_prev[c] = new vcf_t();
			cross_fade_counter[c] = 0;
			cross_fade[c] = false;
		}

		cross_fade_increment = 800;
	}

	~XFXFilterModule() {
		for (int c = 0; c < NUM_CHANNELS; c++) {
			delete vcf[c];
			delete vcf_prev[c];
		}
	}

	json_t *dataToJson() override {
		json_t *rootJ = json_object();
		json_t *modeJ = json_integer(settings.mode);
		json_object_set_new(rootJ, "mode", modeJ);
		return rootJ;
	}

	void dataFromJson(json_t *rootJ) override {
		json_t *modeJ = json_object_get(rootJ, "mode");
		if (modeJ) {
			settings.mode = json_integer_value(modeJ);
		}
	}

	void onRandomize() override {
		settings.mode = rand() % NUM_MODES;
	}
	
	void process(const ProcessArgs &args) override;
};


void XFXFilterModule::process(const ProcessArgs &args) {
	int system_sample_rate = args.sampleRate;

	int num_channels = 0;
	if (inputs[IN1_INPUT].channels > num_channels && inputs[IN1_INPUT].isConnected()) {
		num_channels = inputs[IN1_INPUT].channels;
	}
	if (inputs[IN2_INPUT].channels > num_channels && inputs[IN2_INPUT].isConnected()) {
		num_channels = inputs[IN2_INPUT].channels;
	}
	outputs[OUT1_OUTPUT].setChannels(num_channels);
	outputs[OUT2_OUTPUT].setChannels(num_channels);

	mode_with_mod = settings.mode;
	mode_with_mod += (int)(0.1*(NUM_MODES-1)*inputs[MODE_INPUT].getVoltage() + 0.5f);
	if (mode_with_mod < 0) {
		mode_with_mod = 0;
	}
	else if (mode_with_mod > NUM_MODES-1) {
		mode_with_mod = NUM_MODES-1;
	}

	if (mode_with_mod != mode_with_mod_prev) {
		mode_with_mod_prev_cf = mode_with_mod_prev;
		for (int c = 0; c < num_channels; c++) {
			vcf_t *swap = vcf_prev[c];
			vcf_prev[c] = vcf[c];
			vcf[c] = swap;
			// Start cross fade
			cross_fade[c] = true;
			cross_fade_counter[c] = 0.0;
		}
		mode_with_mod_prev = mode_with_mod;
	}

	float filter_resonance_with_mod = params[RESONANCE_PARAM].getValue();
	filter_resonance_with_mod += 0.1*(-1.0f + 2.0f*params[RESONANCE_TRIM_PARAM].getValue())*inputs[RESONANCE_INPUT].getVoltage();
	filter_resonance_with_mod = clamp(filter_resonance_with_mod, 0.0, 1.0);
	float filter_resonance_with_mod_value = filter_resonance_with_mod;

	float filter_drive_with_mod = params[DRIVE_PARAM].getValue();
	filter_drive_with_mod += 0.1*(-1.0f + 2.0f*params[DRIVE_TRIM_PARAM].getValue())*inputs[DRIVE_INPUT].getVoltage();
	filter_drive_with_mod = clamp(filter_drive_with_mod, 0.0, 1.0);

	for (int c = 0; c < num_channels; c++) {
		float filter_frequency_with_mod = params[FREQUENCY_PARAM].getValue();
		if (c < inputs[FREQUENCY_INPUT].channels) {
			filter_frequency_with_mod += 0.1*(-1.0f + 2.0f*params[FREQUENCY_TRIM_PARAM].getValue())*inputs[FREQUENCY_INPUT].getVoltage(c);
		}
		else {
			filter_frequency_with_mod += 0.1*(-1.0f + 2.0f*params[FREQUENCY_TRIM_PARAM].getValue())*inputs[FREQUENCY_INPUT].getVoltage();
		}
		filter_frequency_with_mod = clamp(filter_frequency_with_mod, 0.0, 1.0);
		if (filter_frequency_with_mod != filter_frequency_with_mod_prev[c]) {
			filter_frequency_with_mod_value[c] = 2*powf(10, 1 + 3*filter_frequency_with_mod);
			if (filter_frequency_with_mod_value[c] > 22e3) {
				filter_frequency_with_mod_value[c] = 22e3;
			}
			filter_frequency_with_mod_prev[c] = filter_frequency_with_mod;
		}

		float4x32 filter_in = zeros;
		filter_in[0] = 0.1*clamp(inputs[IN1_INPUT].getVoltage(c), -100.0, 100.0);
		filter_in[1] = 0.1*clamp(inputs[IN2_INPUT].getVoltage(c), -100.0, 100.0);

		float gain = 1.0;
		if (mode_with_mod != FILTER1_TYPE_BYPASS) {
			gain = powf(10, (40*filter_drive_with_mod/20));
			filter_in[0] *= gain;
			filter_in[1] *= gain;
		}

		float4x32 filter_out = {0.0, 0.0, 0.0, 0.0};
		if (mode_with_mod == FILTER1_TYPE_BYPASS) {
			filter_out = filter_in;
		}
		else {
			filter_out = vcf[c]->tick_simd(system_sample_rate, filter_frequency_with_mod_value[c], filter_resonance_with_mod_value, mode_with_mod, 4, filter_in);
		}

		filter_out[0] *= tanh(1.0)/tanh(gain);
		filter_out[1] *= tanh(1.0)/tanh(gain);

		if (cross_fade[c]) {
			float4x32 filter_in_prev = zeros;
			filter_in_prev[0] = 0.1*inputs[IN1_INPUT].getVoltage(c);
			filter_in_prev[1] = 0.1*inputs[IN2_INPUT].getVoltage(c);

			float gain = 1.0;
			if (mode_with_mod_prev_cf != FILTER1_TYPE_BYPASS) {
				gain = powf(10, (40*filter_drive_with_mod/20));
				filter_in_prev[0] *= gain;
				filter_in_prev[1] *= gain;
			}

			float4x32 filter_out_prev = {0.0, 0.0, 0.0, 0.0};
			if (mode_with_mod_prev_cf == FILTER1_TYPE_BYPASS) {
				filter_out_prev = filter_in_prev;
			}
			else {
				filter_out_prev = vcf_prev[c]->tick_simd(system_sample_rate, filter_frequency_with_mod_value[c], filter_resonance_with_mod_value, mode_with_mod_prev_cf, 4, filter_in_prev);
			}

			filter_out_prev[0] *= tanh(1.0)/tanh(gain);
			filter_out_prev[1] *= tanh(1.0)/tanh(gain);

			float cross_fader = (float)cross_fade_counter[c]/system_sample_rate;
			filter_out[0] = cross_fader*filter_out[0] + (1.0-cross_fader)*filter_out_prev[0];
			filter_out[1] = cross_fader*filter_out[1] + (1.0-cross_fader)*filter_out_prev[1];

			if (cross_fade_counter[c] < system_sample_rate) {
				cross_fade_counter[c] += cross_fade_increment;
			}
			if (cross_fade_counter[c] >= system_sample_rate) {
				cross_fade[c] = false;
			}
		}

		float filter_mix_with_mod = params[MIX_PARAM].getValue();
		filter_mix_with_mod += 0.1*inputs[MIX_INPUT].getVoltage();
		filter_mix_with_mod = clamp(filter_mix_with_mod, 0.0, 1.0);

		outputs[OUT1_OUTPUT].setVoltage((1.0f - filter_mix_with_mod)*inputs[IN1_INPUT].getVoltage(c) + filter_mix_with_mod*10*filter_out[0], c);
		outputs[OUT2_OUTPUT].setVoltage((1.0f - filter_mix_with_mod)*inputs[IN2_INPUT].getVoltage(c) + filter_mix_with_mod*10*filter_out[1], c);
	}
}

struct XFXFilterLargeKnob : SvgKnob {
    XFXFilterLargeKnob() {
        box.size = Vec(54, 54);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSvg(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterLargeKnob.svg")));
    }
};

struct XFXFilterMediumKnob : SvgKnob {
    XFXFilterMediumKnob() {
        box.size = Vec(42, 42);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSvg(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterMediumKnob.svg")));
    }
};

struct XFXFilterMediumSnapKnob : SvgKnob {
    XFXFilterMediumSnapKnob() {
        box.size = Vec(42, 42);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSvg(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterMediumKnob.svg")));
		snap = true;
    }
};

struct XFXFilterSmallKnob : SvgKnob {
    XFXFilterSmallKnob() {
        box.size = Vec(36, 36);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSvg(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterSmallKnob.svg")));
    }
};

struct XFXFilterPort : SvgPort {
	XFXFilterPort() {
		setSvg(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterPort.svg")));
	}
};

static const char *mode_display_names[] = {
    "Bypass",
    "S-K LP 12",
    "S-K HP 6",
    "SVF LP 12",
    "SVF LP 24",
    "SVF BP 6",
    "SVF BP 12",
    "SVF HP 12",
    "SVF HP 24",
	"SVF Peak 12",
	"SVF Peak 24",
    "LD LP 6",
    "LD LP 12",
    "LD LP 18",
    "LD LP 24",
    "LD BP 6",
    "LD BP 12",
    "LD HP 6",
    "LD HP 12",
    "LD HP 18",
    "LD HP 24",
    "LD HP 12 + LP 6",
    "LD HP 18 + LP 6",
    "LD Notch",
    "LD Notch + LP 6",
    "LD Phase",
    "LD Phase + LP 6",
	"Diode",
    "Dual Reso 1",
    "Dual Reso 2",
    "Dual Reso 3",
    "Comb +",
    "Comb -",
	"FM",
	"RM",
	"BITCRUSH",
};

static const char *mode_menu_names[] = {
	"Bypass",
	"Sallen-Key Lowpass 12",
	"Sallen-Key Highpass 6",
	"State Variable Lowpass 12",
	"State Variable Lowpass 24",
	"State Variable Bandpass 6",
	"State Variable Bandpass 12",
	"State Variable Highpass 12",
	"State Variable Highpass 24",
	"State Variable Peak 12",
	"State Variable Peak 24",
	"Transistor Ladder Lowpass 6",
	"Transistor Ladder Lowpass 12",
	"Transistor Ladder Lowpass 18",
	"Transistor Ladder Lowpass 24",
	"Transistor Ladder Bandpass 6",
	"Transistor Ladder Bandpass 12",
	"Transistor Ladder Highpass 6",
	"Transistor Ladder Highpass 12",
	"Transistor Ladder Highpass 18",
	"Transistor Ladder Highpass 24",
	"Transistor Ladder Highpass 12 + Lowpass 6",
	"Transistor Ladder Highpass 18 + Lowpass 6",
	"Transistor Ladder Notch",
	"Transistor Ladder Notch + Lowpass 6",
	"Transistor Ladder Phase",
	"Transistor Ladder Phase + Lowpass 6",
	"Diode Ladder",
	"Dual Resonator 1",
	"Dual Resonator 2",
	"Dual Resonator 3",
	"Comb +",
	"Comb -",
	"FM",
	"RM",
	"Bitcrusher",
};

struct XFXFilterDisplayItem : MenuItem {
	XFXFilterModule *module;
	int num;

	void onAction(const event::Action &e) override {
		module->settings.mode = num;
	}

	void step() override {
		rightText = (module->settings.mode == num) ? "✔" : "";
		MenuItem::step();
	}
};


struct SallenKeyMenu : MenuItem {
	XFXFilterModule *module;

	Menu *createChildMenu() override {
		Menu *menu = new Menu();
		for (int i = 1; i < 3; i++) {
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[i], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, i));
		}
		return menu;
	}
};

struct StateVariableMenu : MenuItem {
	XFXFilterModule *module;

	Menu *createChildMenu() override {
		Menu *menu = new Menu();
		for (int i = 3; i < 11; i++) {
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[i], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, i));
		}
		return menu;
	}
};

struct LadderMenu : MenuItem {
	XFXFilterModule *module;

	Menu *createChildMenu() override {
		Menu *menu = new Menu();
		for (int i = 11; i < 27; i++) {
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[i], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, i));
		}
		return menu;
	}
};

struct DualResonatorMenu : MenuItem {
	XFXFilterModule *module;

	Menu *createChildMenu() override {
		Menu *menu = new Menu();
		for (int i = 28; i < 31; i++) {
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[i], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, i));
		}
		return menu;
	}
};

struct CombMenu : MenuItem {
	XFXFilterModule *module;

	Menu *createChildMenu() override {
		Menu *menu = new Menu();
		for (int i = 31; i < 33; i++) {
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[i], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, i));
		}
		return menu;
	}
};

struct XFXFilterDisplay : OpaqueWidget {
	XFXFilterModule *module = NULL;

	XFXFilterDisplay() {
	}

	void draw(const DrawArgs &args) override {
		/*
		NVGcolor backgroundColor = nvgRGB(255, 255, 255);
		NVGcolor borderColor = nvgRGB(255, 0, 0);
		nvgBeginPath(args.vg);
		nvgRoundedRect(args.vg, 0.0, 0.0, box.size.x, box.size.y, 5.0);
		nvgFillColor(args.vg, backgroundColor);
		nvgFill(args.vg);
		nvgStrokeWidth(args.vg, 1.0);
		nvgStrokeColor(args.vg, borderColor);
		nvgStroke(args.vg);
		*/

		std::shared_ptr<Font> font = APP->window->loadFont(asset::plugin(pluginInstance, "res/Segment14.ttf"));

		nvgFontSize(args.vg, 10);
		if (font) nvgFontFaceId(args.vg, font->handle);
		nvgTextLetterSpacing(args.vg, 2.5);

		Vec textPos = Vec(9, 15);
		NVGcolor textColor = nvgRGB(0xaf, 0xd2, 0x2c);
		nvgFillColor(args.vg, nvgTransRGBA(textColor, 20));
		nvgText(args.vg, textPos.x, textPos.y, "~~~~~~~~~~~~~~~", NULL);
		nvgFillColor(args.vg, textColor);
		if (module) {
			nvgText(args.vg, textPos.x, textPos.y, mode_display_names[module->mode_with_mod], NULL);
		}
		else {
			nvgText(args.vg, textPos.x, textPos.y, "PICK ME", NULL);
		}
	}

	void onButton(const event::Button &e) override {
		if (e.action == GLFW_PRESS && e.button == GLFW_MOUSE_BUTTON_LEFT) {
			ui::Menu *menu = createMenu();

			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[FILTER1_TYPE_BYPASS], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, FILTER1_TYPE_BYPASS));
			menu->addChild(construct<SallenKeyMenu>(&MenuItem::text, "Sallen-Key", &SallenKeyMenu::module, module));
			menu->addChild(construct<StateVariableMenu>(&MenuItem::text, "State Variable", &StateVariableMenu::module, module));
			menu->addChild(construct<LadderMenu>(&MenuItem::text, "Transistor Ladder", &LadderMenu::module, module));
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[FILTER1_TYPE_DIODE], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, FILTER1_TYPE_DIODE));
			menu->addChild(construct<DualResonatorMenu>(&MenuItem::text, "Dual Resonator", &DualResonatorMenu::module, module));
			menu->addChild(construct<CombMenu>(&MenuItem::text, "Comb", &CombMenu::module, module));
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[FILTER1_TYPE_FM], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, FILTER1_TYPE_FM));
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[FILTER1_TYPE_RM], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, FILTER1_TYPE_RM));
			menu->addChild(construct<XFXFilterDisplayItem>(&MenuItem::text, mode_menu_names[FILTER1_TYPE_BITCRUSH], &XFXFilterDisplayItem::module, module, &XFXFilterDisplayItem::num, FILTER1_TYPE_BITCRUSH));
		}
	}
};

struct XFXFilterModuleWidget : ModuleWidget {
	XFXFilterModuleWidget(XFXFilterModule *module) {
		setModule(module);
		setPanel(APP->window->loadSvg(asset::plugin(pluginInstance, "res/XFXFilterPanel.svg")));

		XFXFilterDisplay *display = new XFXFilterDisplay();
		display->box.pos = Vec(15, 219);
		display->box.size = Vec(box.size.x - 30, 22);
		display->module = module;
		addChild(display);

		addChild(createWidget<ScrewSilver>(Vec(RACK_GRID_WIDTH, 0)));
		addChild(createWidget<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, 0)));
		addChild(createWidget<ScrewSilver>(Vec(RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));
		addChild(createWidget<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));

		addParam(createParam<XFXFilterMediumKnob>(Vec(0.2*box.size.x - 39.74/2, 94.3 - 39.74/2), module, XFXFilterModule::DRIVE_PARAM));
		addParam(createParam<XFXFilterSmallKnob>(Vec(0.2*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::DRIVE_TRIM_PARAM));
		addInput(createInput<XFXFilterPort>(Vec(0.2*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::DRIVE_INPUT));

		addParam(createParam<XFXFilterLargeKnob>(Vec(0.5*box.size.x - 50.14/2, 94.3 - 50.14/2), module, XFXFilterModule::FREQUENCY_PARAM));
		addParam(createParam<XFXFilterSmallKnob>(Vec(0.5*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::FREQUENCY_TRIM_PARAM));
		addInput(createInput<XFXFilterPort>(Vec(0.5*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::FREQUENCY_INPUT));

		addParam(createParam<XFXFilterMediumKnob>(Vec(0.8*box.size.x - 39.74/2, 94.3 - 39.74/2), module, XFXFilterModule::RESONANCE_PARAM));
		addParam(createParam<XFXFilterSmallKnob>(Vec(0.8*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::RESONANCE_TRIM_PARAM));
		addInput(createInput<XFXFilterPort>(Vec(0.8*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::RESONANCE_INPUT));

		addParam(createParam<XFXFilterMediumKnob>(Vec(box.size.x/2 - 39.74/2, 270 - 39.74/2), module, XFXFilterModule::MIX_PARAM));
		addInput(createInput<XFXFilterPort>(Vec(box.size.x/2 - 50 - 11.635, 270 - 10.08), module, XFXFilterModule::MODE_INPUT));
		addInput(createInput<XFXFilterPort>(Vec(box.size.x/2 + 50 - 11.635, 270 - 10.08), module, XFXFilterModule::MIX_INPUT));

		addInput(createInput<XFXFilterPort>(Vec(33.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN1_INPUT));
		addInput(createInput<XFXFilterPort>(Vec(61.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN2_INPUT));

		addOutput(createOutput<XFXFilterPort>(Vec(145.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT1_OUTPUT));
		addOutput(createOutput<XFXFilterPort>(Vec(173.8 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT2_OUTPUT));
	}
};

Model *modelXFXFilterModule = createModel<XFXFilterModule, XFXFilterModuleWidget>("Blamsoft-XFXF35");
