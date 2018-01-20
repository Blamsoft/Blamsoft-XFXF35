#include "XFXFilter.hpp"
#include "types.h"
#include "simd.h"
#include "circular.h"
#include "oversample.h"
#include "vcf.h"

#define NUM_MODES 36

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

	float filter_frequency_with_mod_prev;
	float filter_frequency_with_mod_value;

	vcf_t *vcf;

	double cross_fade_counter;
	double cross_fade_increment;
	bool cross_fade;

	SettingsData settings;

	XFXFilterModule() : Module(NUM_PARAMS, NUM_INPUTS, NUM_OUTPUTS, NUM_LIGHTS) {
		settings.mode = 1;
		filter_frequency_with_mod_prev = -1.0;
		filter_frequency_with_mod_value = 2000;

		vcf = new vcf_t();

		cross_fade_counter = 0;
		cross_fade_increment = 20;
		cross_fade = false;
	}

	~XFXFilterModule() {
		delete vcf;
	}

	json_t *toJson() override {
		json_t *rootJ = json_object();
		json_t *modeJ = json_integer(settings.mode);
		json_object_set_new(rootJ, "mode", modeJ);
		return rootJ;
	}

	void fromJson(json_t *rootJ) override {
		json_t *modeJ = json_object_get(rootJ, "mode");
		if (modeJ) {
			settings.mode = json_integer_value(modeJ);
		}
	}
	
	void step() override;
};


void XFXFilterModule::step() {
	int system_sample_rate = engineGetSampleRate();

	float filter_frequency_with_mod = params[FREQUENCY_PARAM].value;
	filter_frequency_with_mod += 0.1*params[FREQUENCY_TRIM_PARAM].value*inputs[FREQUENCY_INPUT].value;
	filter_frequency_with_mod = clampf(filter_frequency_with_mod, 0.0, 1.0);
	if (filter_frequency_with_mod != filter_frequency_with_mod_prev) {
    	filter_frequency_with_mod_value = 2*powf(10, 1 + 3*filter_frequency_with_mod);
        filter_frequency_with_mod_prev = filter_frequency_with_mod;
    }

	float filter_resonance_with_mod = params[RESONANCE_PARAM].value;
	filter_resonance_with_mod += 0.1*params[RESONANCE_TRIM_PARAM].value*inputs[RESONANCE_INPUT].value;
	filter_resonance_with_mod = clampf(filter_resonance_with_mod, 0.0, 1.0);
	float filter_resonance_with_mod_value = filter_resonance_with_mod;

	float4x32 filter_in = zeros;
	filter_in[0] = 0.1*inputs[IN1_INPUT].value;
	filter_in[1] = 0.1*inputs[IN2_INPUT].value;

	float filter_drive_with_mod = params[DRIVE_PARAM].value;
	filter_drive_with_mod += 0.1*params[DRIVE_TRIM_PARAM].value*inputs[DRIVE_INPUT].value;
	filter_drive_with_mod = clampf(filter_drive_with_mod, 0.0, 1.0);

	float gain = 1.0;
	
	if (settings.mode != FILTER1_TYPE_BYPASS) {
		gain = powf(10, (40*filter_drive_with_mod/20));
	}
	filter_in[0] *= gain;
	filter_in[1] *= gain;

	float4x32 filter_out = {0.0, 0.0, 0.0, 0.0};
	if (settings.mode == FILTER1_TYPE_BYPASS) {
		filter_out = filter_in;
	}
	else {
		filter_out = vcf->tick_simd(system_sample_rate, filter_frequency_with_mod_value, filter_resonance_with_mod_value, settings.mode, 4, filter_in);
	}

	filter_out[0] *= tanh(1.0)/tanh(gain);
	filter_out[0] *= tanh(1.0)/tanh(gain);

	float filter_mix = params[MIX_PARAM].value;

	outputs[OUT1_OUTPUT].value = (1.0f - filter_mix)*inputs[IN1_INPUT].value + filter_mix*10*filter_out[0];
	outputs[OUT2_OUTPUT].value = (1.0f - filter_mix)*inputs[IN2_INPUT].value + filter_mix*10*filter_out[1];
}

struct XFXFilterLargeKnob : SVGKnob {
    XFXFilterLargeKnob() {
        box.size = Vec(54, 54);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSVG(SVG::load(assetPlugin(plugin, "res/XFXFilterLargeKnob.svg")));
    }
};

struct XFXFilterMediumKnob : SVGKnob {
    XFXFilterMediumKnob() {
        box.size = Vec(42, 42);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSVG(SVG::load(assetPlugin(plugin, "res/XFXFilterMediumKnob.svg")));
    }
};

struct XFXFilterMediumSnapKnob : SVGKnob {
    XFXFilterMediumSnapKnob() {
        box.size = Vec(42, 42);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSVG(SVG::load(assetPlugin(plugin, "res/XFXFilterMediumKnob.svg")));
		snap = true;
    }
};

struct XFXFilterSmallKnob : SVGKnob {
    XFXFilterSmallKnob() {
        box.size = Vec(36, 36);
        minAngle = -0.75*M_PI;
        maxAngle = 0.75*M_PI;
        setSVG(SVG::load(assetPlugin(plugin, "res/XFXFilterSmallKnob.svg")));
    }
};

struct XFXFilterPort : SVGPort {
	XFXFilterPort() {
		background->svg = SVG::load(assetPlugin(plugin, "res/XFXFilterPort.svg"));
		background->wrap();
		box.size = background->box.size;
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
	"Ladder Lowpass 6",
	"Ladder Lowpass 12",
	"Ladder Lowpass 18",
	"Ladder Lowpass 24",
	"Ladder Bandpass 6",
	"Ladder Bandpass 12",
	"Ladder Highpass 6",
	"Ladder Highpass 12",
	"Ladder Highpass 18",
	"Ladder Highpass 24",
	"Ladder Highpass 12 + Lowpass 6",
	"Ladder Highpass 18 + Lowpass 6",
	"Ladder Notch",
	"Ladder Notch + Lowpass 6",
	"Ladder Phase",
	"Ladder Phase + Lowpass 6",
	"Diode Lowpass 24",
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
	void onAction(EventAction &e) override {
		module->settings.mode = num;
	}
};

struct XFXFilterDisplay : OpaqueWidget {
	XFXFilterModule *module;
	std::shared_ptr<Font> font;

	XFXFilterDisplay() {
		font = Font::load(assetPlugin(plugin, "res/Segment14.ttf"));
	}

	void draw(NVGcontext *vg) override {
		int mode = module->settings.mode;

		/*
		NVGcolor backgroundColor = nvgRGB(255, 255, 255);
		NVGcolor borderColor = nvgRGB(255, 0, 0);
		nvgBeginPath(vg);
		nvgRoundedRect(vg, 0.0, 0.0, box.size.x, box.size.y, 5.0);
		nvgFillColor(vg, backgroundColor);
		nvgFill(vg);
		nvgStrokeWidth(vg, 1.0);
		nvgStrokeColor(vg, borderColor);
		nvgStroke(vg);
		*/

		nvgFontSize(vg, 10);
		nvgFontFaceId(vg, font->handle);
		nvgTextLetterSpacing(vg, 2.5);

		Vec textPos = Vec(9, 15);
		NVGcolor textColor = nvgRGB(0xaf, 0xd2, 0x2c);
		nvgFillColor(vg, nvgTransRGBA(textColor, 20));
		nvgText(vg, textPos.x, textPos.y, "~~~~~~~~~~~~~~~", NULL);
		nvgFillColor(vg, textColor);
		nvgText(vg, textPos.x, textPos.y, mode_display_names[mode], NULL);
	}

	void onMouseDown(EventMouseDown &e) override {
		if (e.button != 0) {
			return;
		}
		Menu *menu = gScene->createMenu();
		for (int i = 0; i < NUM_MODES; i++) {
			XFXFilterDisplayItem *modeItem = new XFXFilterDisplayItem();
			modeItem->module = module;
			modeItem->text = mode_menu_names[i];
			modeItem->num = i;
			menu->pushChild(modeItem);
		}

		e.target = this;
		e.consumed = true;
	}
};

XFXFilterModuleWidget::XFXFilterModuleWidget() {
	XFXFilterModule *module = new XFXFilterModule();
	setModule(module);
	box.size = Vec(14*RACK_GRID_WIDTH, RACK_GRID_HEIGHT);

	{
		SVGPanel *panel = new SVGPanel();
		panel->box.size = box.size;
		panel->setBackground(SVG::load(assetPlugin(plugin, "res/XFXFilterPanel.svg")));
		addChild(panel);
	}

	{
		XFXFilterDisplay *display = new XFXFilterDisplay();
		display->box.pos = Vec(15, 219);
		display->box.size = Vec(box.size.x - 30, 22);
		display->module = module;
		addChild(display);
	}

	addParam(createParam<XFXFilterMediumKnob>(Vec(box.size.x/2 - 39.74/2, 270 - 39.74/2), module, XFXFilterModule::MIX_PARAM, 0.0, 1.0, 1.0));

	addChild(createScrew<ScrewSilver>(Vec(RACK_GRID_WIDTH, 0)));
	addChild(createScrew<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, 0)));
	addChild(createScrew<ScrewSilver>(Vec(RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));
	addChild(createScrew<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));

	addParam(createParam<XFXFilterMediumKnob>(Vec(0.2*box.size.x - 39.74/2, 94.3 - 39.74/2), module, XFXFilterModule::DRIVE_PARAM, 0.0, 1.0, 0.0));
	addParam(createParam<XFXFilterSmallKnob>(Vec(0.2*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::DRIVE_TRIM_PARAM, 0.0, 1.0, 0.5));
	addInput(createInput<XFXFilterPort>(Vec(0.2*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::DRIVE_INPUT));

	addParam(createParam<XFXFilterLargeKnob>(Vec(0.5*box.size.x - 50.14/2, 94.3 - 50.14/2), module, XFXFilterModule::FREQUENCY_PARAM, 0.0, 1.0, 0.25));
	addParam(createParam<XFXFilterSmallKnob>(Vec(0.5*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::FREQUENCY_TRIM_PARAM, 0.0, 1.0, 0.5));
	addInput(createInput<XFXFilterPort>(Vec(0.5*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::FREQUENCY_INPUT));

	addParam(createParam<XFXFilterMediumKnob>(Vec(0.8*box.size.x - 39.74/2, 94.3 - 39.74/2), module, XFXFilterModule::RESONANCE_PARAM, 0.0, 1.0, 0.0));
	addParam(createParam<XFXFilterSmallKnob>(Vec(0.8*box.size.x - 25.78/2, 141.8 - 25.78/2), module, XFXFilterModule::RESONANCE_TRIM_PARAM, 0.0, 1.0, 0.5));
	addInput(createInput<XFXFilterPort>(Vec(0.8*box.size.x - 11.635, 177.0 - 10.08), module, XFXFilterModule::RESONANCE_INPUT));

	addInput(createInput<XFXFilterPort>(Vec(33.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN1_INPUT));
	addInput(createInput<XFXFilterPort>(Vec(61.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN2_INPUT));

	addOutput(createOutput<XFXFilterPort>(Vec(145.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT1_OUTPUT));
	addOutput(createOutput<XFXFilterPort>(Vec(173.8 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT2_OUTPUT));
}
