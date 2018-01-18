#include "XFXFilter.hpp"
#include "types.h"
#include "properties.h"
#include "tan.h"
#include "simd.h"
#include "circular.h"
#include "resample.h"
#include "reverb.h"

#define NUM_MODES 33

struct XFXFilterModule : Module {
	enum ParamIds {
		MODE_PARAM,
		NUM_PARAMS
	};
	enum InputIds {
		LOW_TIME_INPUT,
		MID_TIME_INPUT,
		DAMPING_INPUT,
		DELAY_INPUT,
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

	int mode;
	data_t *properties;
	reverb_t *reverb;
	circular_buffer_t *in_samples;
	circular_buffer_t *internal_samples;
	circular_buffer_t *effect_samples;
	circular_buffer_t *out_samples;
	resample_t *resampler;

	XFXFilterModule() : Module(NUM_PARAMS, NUM_INPUTS, NUM_OUTPUTS, NUM_LIGHTS) {
		properties = new data_t();
		reverb = new reverb_t(properties);
		in_samples = new circular_buffer_t();
		internal_samples = new circular_buffer_t();
		effect_samples = new circular_buffer_t();
		out_samples = new circular_buffer_t();
		resampler = new resample_t();
		mode = 0;
	}

	~XFXFilterModule() {
		delete properties;
		delete reverb;
		delete in_samples;
		delete internal_samples;
		delete effect_samples;
		delete out_samples;
		delete resampler;
	}
	
	void step() override;
};


void XFXFilterModule::step() {
	mode = (int)params[MODE_PARAM].value;
	/*
	int system_sample_rate = engineGetSampleRate();

	properties->fx_Filter_enable = params[ENABLE_PARAM].value > 0;

	properties->fx_Filter_low_time_with_mod = params[LOW_TIME_PARAM].value;
	properties->fx_Filter_low_time_with_mod += 0.1*inputs[LOW_TIME_INPUT].value;
	properties->fx_Filter_low_time_with_mod = clampf(properties->fx_Filter_low_time_with_mod, 0.0, 1.0);

	properties->fx_Filter_mid_time_with_mod = params[MID_TIME_PARAM].value;
	properties->fx_Filter_mid_time_with_mod += 0.1*inputs[MID_TIME_INPUT].value;
	properties->fx_Filter_mid_time_with_mod = clampf(properties->fx_Filter_mid_time_with_mod, 0.0, 1.0);

	properties->fx_Filter_crossover_with_mod = params[CROSSOVER_PARAM].value;
	properties->fx_Filter_crossover_with_mod = clampf(properties->fx_Filter_crossover_with_mod, 0.0, 1.0);

	properties->fx_Filter_damping_with_mod = params[DAMPING_PARAM].value;
	properties->fx_Filter_damping_with_mod += 0.1*inputs[DAMPING_INPUT].value;
	properties->fx_Filter_damping_with_mod = clampf(properties->fx_Filter_damping_with_mod, 0.0, 1.0);

	properties->fx_Filter_delay_with_mod = params[DELAY_PARAM].value;
	properties->fx_Filter_delay_with_mod += 0.1*inputs[DELAY_INPUT].value;
	properties->fx_Filter_delay_with_mod = clampf(properties->fx_Filter_delay_with_mod, 0.0, 1.0);

	properties->fx_Filter_mod_amt_with_mod = params[MOD_AMOUNT_PARAM].value;
	properties->fx_Filter_mod_amt_with_mod = clampf(properties->fx_Filter_mod_amt_with_mod, 0.0, 1.0);

	properties->fx_Filter_mod_rate_with_mod = params[MOD_RATE_PARAM].value;
	properties->fx_Filter_mod_rate_with_mod = clampf(properties->fx_Filter_mod_rate_with_mod, 0.0, 1.0);

	properties->fx_Filter_mix_with_mod = params[MIX_PARAM].value;
	properties->fx_Filter_mix_with_mod += 0.1*inputs[MIX_INPUT].value;
	properties->fx_Filter_mix_with_mod = clampf(properties->fx_Filter_mix_with_mod, 0.0, 1.0);

	double rho = (double)system_sample_rate/INTERNAL_SAMPLE_RATE;
	float4x32 input_vec = zeros;
	input_vec[0] = inputs[IN1_INPUT].value;
	input_vec[1] = inputs[IN2_INPUT].value;
	in_samples->pushSample(input_vec);
	resampler->ccrma(in_samples, internal_samples, 1.0/rho, true);
	while (out_samples->offset() < 1) {
		properties->tick(1);
		float4x32 effect_vec = Filter->tick(properties->fx_Filter_enable, internal_samples->popSample());
		if (system_sample_rate != INTERNAL_SAMPLE_RATE) {
            effect_samples->pushSample(effect_vec);
            resampler->ccrma(effect_samples, out_samples, rho, true);
        }
        else {
            out_samples->pushSample(effect_vec);
        }
	}
	float4x32 sample = out_samples->popSample();
	outputs[OUT1_OUTPUT].value = sample[0];
	outputs[OUT2_OUTPUT].value = sample[1];
	*/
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

static const char *mode_names[] = {
    "Bypass",
    "S-K LP 12",
    "S-K HP 6",
    "SVF LP 12",
    "SVF LP 24",
    "SVF BP 6",
    "SVF BP 12",
    "SVF HP 12",
    "SVF HP 24",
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
    "Dual Reso 1",
    "Dual Reso 2",
    "Dual Reso 3",
    "Comb +",
    "Comb -",
	"SVF Peak 12",
	"SVF Peak 24",
	"AM",
};

struct XFXFilterDisplay : TransparentWidget {
	XFXFilterModule *module;
	std::shared_ptr<Font> font;

	XFXFilterDisplay() {
		font = Font::load(assetPlugin(plugin, "res/Segment14.ttf"));
	}

	void draw(NVGcontext *vg) override {
		int mode = module->mode;

		nvgFontSize(vg, 10);
		nvgFontFaceId(vg, font->handle);
		nvgTextLetterSpacing(vg, 2.5);

		Vec textPos = Vec(10, 185);
		NVGcolor textColor = nvgRGB(0xaf, 0xd2, 0x2c);
		nvgFillColor(vg, nvgTransRGBA(textColor, 20));
		nvgText(vg, textPos.x, textPos.y, "~~~~~~~~~~~~~~~", NULL);
		nvgFillColor(vg, textColor);
		nvgText(vg, textPos.x, textPos.y, mode_names[mode], NULL);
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
		display->box.pos = Vec(14, 53);
		display->box.size = Vec(148, 56);
		display->module = module;
		addChild(display);
	}

	addParam(createParam<XFXFilterMediumSnapKnob>(Vec(box.size.x/2 - 39.74/2, 276.7 - 39.74/2), module, XFXFilterModule::MODE_PARAM, 0.0, NUM_MODES-1, 0.0));

	/*

	addChild(createScrew<ScrewSilver>(Vec(RACK_GRID_WIDTH, 0)));
	addChild(createScrew<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, 0)));
	addChild(createScrew<ScrewSilver>(Vec(RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));
	addChild(createScrew<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));

	addParam(createParam<XFXFilterSwitch>(Vec(170.8 - 13.34/2, 48), module, XFXFilterModule::ENABLE_PARAM, 0.0, 1.0, 1.0));

	addParam(createParam<XFXFilterMediumKnob>(Vec(60.0 - 39.74/2, 88.4 - 39.74/2), module, XFXFilterModule::MID_TIME_PARAM, 0.0, 1.0, 0.4));
	addParam(createParam<XFXFilterMediumKnob>(Vec(60.0 - 39.74/2, 141.8 - 39.74/2), module, XFXFilterModule::LOW_TIME_PARAM, 0.0, 1.0, 0.4));

	addParam(createParam<XFXFilterSmallKnob>(Vec(60.0 - 33.44/2, 198.5 - 33.44/2), module, XFXFilterModule::DAMPING_PARAM, 0.0, 1.0, 0.5));
	addParam(createParam<XFXFilterSmallKnob>(Vec(60.0 - 33.44/2, 265.7 - 33.44/2), module, XFXFilterModule::DELAY_PARAM, 0.0, 1.0, 0.25));

	addParam(createParam<XFXFilterMediumKnob>(Vec(172.1 - 39.74/2, 113.6 - 39.74/2), module, XFXFilterModule::CROSSOVER_PARAM, 0.0, 1.0, 0.5));
	addParam(createParam<XFXFilterSmallKnob>(Vec(172.1 - 33.44/2, 198.5 - 33.44/2), module, XFXFilterModule::MOD_RATE_PARAM, 0.0, 1.0, 0.5));
	addParam(createParam<XFXFilterSmallKnob>(Vec(172.1 - 33.44/2, 265.7 - 33.44/2), module, XFXFilterModule::MOD_AMOUNT_PARAM, 0.0, 1.0, 0.25));

	addParam(createParam<XFXFilterLargeKnob>(Vec(115.0 - 50.14/2, 224.6 - 50.14/2), module, XFXFilterModule::MIX_PARAM, 0.0, 1.0, 0.25));

	addInput(createInput<XFXFilterPort>(Vec(24.8 - 11.635, 88.4 - 10.08), module, XFXFilterModule::MID_TIME_INPUT));
	addInput(createInput<XFXFilterPort>(Vec(24.8 - 11.635, 141.8 - 10.08), module, XFXFilterModule::LOW_TIME_INPUT));
	addInput(createInput<XFXFilterPort>(Vec(24.8 - 11.635, 198.5 - 10.08), module, XFXFilterModule::DAMPING_INPUT));
	addInput(createInput<XFXFilterPort>(Vec(24.8 - 11.635, 265.7 - 10.08), module, XFXFilterModule::DELAY_INPUT));

	addInput(createInput<XFXFilterPort>(Vec(115.0 - 11.635, 268.3 - 10.08), module, XFXFilterModule::MIX_INPUT));

	addInput(createInput<XFXFilterPort>(Vec(33.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN1_INPUT));
	addInput(createInput<XFXFilterPort>(Vec(61.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::IN2_INPUT));

	addOutput(createOutput<XFXFilterPort>(Vec(145.5 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT1_OUTPUT));
	addOutput(createOutput<XFXFilterPort>(Vec(173.8 - 11.635, 320.6 - 10.08), module, XFXFilterModule::OUT2_OUTPUT));

	*/
}
