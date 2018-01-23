#include "tan.h"
#include "tanh.h"

#define PI 3.14159265358979323846f
#define fabs(x) ((x) > 0 ? (x) : -(x))

#define FILTER1_TYPE_BYPASS 0
#define FILTER1_TYPE_SALLEN_KEY_LOWPASS_12 1
#define FILTER1_TYPE_SALLEN_KEY_HIGHPASS_6 2
#define FILTER1_TYPE_STATE_VARIABLE_LOWPASS_12 3
#define FILTER1_TYPE_STATE_VARIABLE_LOWPASS_24 4
#define FILTER1_TYPE_STATE_VARIABLE_BANDPASS_6 5
#define FILTER1_TYPE_STATE_VARIABLE_BANDPASS_12 6
#define FILTER1_TYPE_STATE_VARIABLE_HIGHPASS_12 7
#define FILTER1_TYPE_STATE_VARIABLE_HIGHPASS_24 8
#define FILTER1_TYPE_STATE_VARIABLE_PEAK_12 9
#define FILTER1_TYPE_STATE_VARIABLE_PEAK_24 10
#define FILTER1_TYPE_LADDER_LOWPASS_6 11
#define FILTER1_TYPE_LADDER_LOWPASS_12 12
#define FILTER1_TYPE_LADDER_LOWPASS_18 13
#define FILTER1_TYPE_LADDER_LOWPASS_24 14
#define FILTER1_TYPE_LADDER_BANDPASS_6 15
#define FILTER1_TYPE_LADDER_BANDPASS_12 16
#define FILTER1_TYPE_LADDER_HIGHPASS_6 17
#define FILTER1_TYPE_LADDER_HIGHPASS_12 18
#define FILTER1_TYPE_LADDER_HIGHPASS_18 19
#define FILTER1_TYPE_LADDER_HIGHPASS_24 20
#define FILTER1_TYPE_LADDER_HIGHPASS_12_LOWPASS_6 21
#define FILTER1_TYPE_LADDER_HIGHPASS_18_LOWPASS_6 22
#define FILTER1_TYPE_LADDER_NOTCH 23
#define FILTER1_TYPE_LADDER_NOTCH_LOWPASS_6 24
#define FILTER1_TYPE_LADDER_PHASE 25
#define FILTER1_TYPE_LADDER_PHASE_LOWPASS_6 26
#define FILTER1_TYPE_DIODE 27
#define FILTER1_TYPE_DUAL_RESONATOR_1 28
#define FILTER1_TYPE_DUAL_RESONATOR_2 29
#define FILTER1_TYPE_DUAL_RESONATOR_3 30
#define FILTER1_TYPE_COMB_PLUS 31
#define FILTER1_TYPE_COMB_MINUS 32
#define FILTER1_TYPE_FM 33
#define FILTER1_TYPE_RM 34
#define FILTER1_TYPE_BITCRUSH 35

#define my_floor(a) (((a) < 0) ? ((int)(a) - 1) : ((int)(a)))

// code.google.com/p/fastapprox/source/browse/trunk/fastapprox
static inline float fastpow2(float p) {
    float offset = (p < 0) ? 1.0f : 0.0f;
    float clipp = (p < -126) ? -126.0f : p;
    int w = (int)clipp;
    float z = clipp - w + offset;
    union { unsigned int i; float f; } v = { (unsigned int) ( (1 << 23) * (clipp + 121.2740575f + 27.7280233f / (4.84252568f - z) - 1.49012907f * z) ) };
    return v.f;
}

inline float4x32 pow(float4x32 x, TJBox_Float32 y) {
    //float4x32 result;
    //result[0] = powf(x[0], y);
    //result[1] = powf(x[1], y);
    //return result;
    if (y) {
        return x*x;
    }
    else {
        return x*x;
    }
}

inline float4x32 fabs_vec(float4x32 x) {
    float4x32 result;
    result[0] = fabs(x[0]);
    result[1] = fabs(x[1]);
    return result;
}

inline TJBox_Float32 tan_lookup(TJBox_Float32 x) {
	if (x < 0) {
		x = -x;
		TJBox_Float32 findex = x*TAN_TABLE_MULT;
		int floored = (int)findex;
		TJBox_Float32 frac = findex - floored; 
		TJBox_Float32 val_1 = *(TJBox_Float32*)(tan_table+floored);
		TJBox_Float32 val_2 = *(TJBox_Float32*)(tan_table+floored+1);
		return -((1 - frac)*val_1 + frac*val_2);
	}
	else { 
		TJBox_Float32 findex = x*TAN_TABLE_MULT;
		int floored = (int)findex;
		TJBox_Float32 frac = findex - floored; 
		TJBox_Float32 val_1 = *(TJBox_Float32*)(tan_table+floored);
		TJBox_Float32 val_2 = *(TJBox_Float32*)(tan_table+floored+1);
		return (1 - frac)*val_1 + frac*val_2;
	}
}

/*
inline TJBox_Float32 tan_lookup_fast(TJBox_Float32 x) {
	if (x < 0) {
		x = -x;
		TJBox_Float32 findex = x*TAN_TABLE_MULT;
		int floored = (int)findex;
		TJBox_Float32 val_1 = *(TJBox_Float32*)(tan_table+floored);
		return -val_1;
	}
	else {
		TJBox_Float32 findex = x*TAN_TABLE_MULT;
		int floored = (int)findex;
		TJBox_Float32 val_1 = *(TJBox_Float32*)(tan_table+floored);
		return val_1;
	}
}
*/

inline TJBox_Float32 tanh_lookup(TJBox_Float32 x) {
	if (x < 0) {
		x = -x;
		TJBox_Float32 findex = x*TANH_TABLE_MULT;
		int floored = (int)findex;
		if (floored > TANH_TABLE_SIZE-2) { 
			return -1.0f;
		}
		else {
			TJBox_Float32 frac = findex - floored; 
			TJBox_Float32 val_1 = *(TJBox_Float32*)(tanh_table+floored);
			TJBox_Float32 val_2 = *(TJBox_Float32*)(tanh_table+floored+1);
			return -((1 - frac)*val_1 + frac*val_2);
		}
	}
	else {
		TJBox_Float32 findex = x*TANH_TABLE_MULT;
		int floored = (int)findex;
		if (floored > TANH_TABLE_SIZE-2) { 
			return 1.0f;
		}
		else {
			TJBox_Float32 frac = findex - floored;
			TJBox_Float32 val_1 = *(TJBox_Float32*)(tanh_table+floored);
			TJBox_Float32 val_2 = *(TJBox_Float32*)(tanh_table+floored+1);
			return (1 - frac)*val_1 + frac*val_2;
		}
	}
}

inline float4x32 tanh(float4x32 x) {
    float4x32 result;
    result[0] = 4.0f*tanh_lookup(0.25f*x[0]);
    result[1] = 4.0f*tanh_lookup(0.25f*x[1]);
    return result;
}

/*
inline TJBox_Float32 tanh_lookup_fast(TJBox_Float32 x) {
	if (x < 0) {
		x = -x;
		TJBox_Float32 findex = x*TANH_TABLE_MULT;
		int floored = (int)findex;
		if (floored > TANH_TABLE_SIZE-2) { 
			return -1.0f;
		}
		else {
			TJBox_Float32 val_1 = *(TJBox_Float32*)(tanh_table+floored);
			return -val_1;
		}
	}
	else {
		TJBox_Float32 findex = x*TANH_TABLE_MULT;
		int floored = (int)findex;
		if (floored > TANH_TABLE_SIZE-2) { 
			return 1.0f;
		}
		else {
			TJBox_Float32 val_1 = *(TJBox_Float32*)(tanh_table+floored);
			return val_1;
		}
	}
}
*/

class pirkle_pole_lp_simd_t {
public:
	float4x32 s_n;
public:
	pirkle_pole_lp_simd_t(void) {
		s_n = zeros;
	}
	void reset(void) {
		s_n = zeros;
	}
	inline float4x32 tick(float4x32 alpha, float4x32 input) {
		float4x32 sum_l = input - s_n;
		float4x32 v_n = alpha*sum_l;
		float4x32 sum_r = v_n + s_n;
		s_n = v_n + sum_r;
		return sum_r;
	}
};

class pirkle_pole_lp_diode_simd_t {
public:
    // Inputs
    float4x32 fb_in;
    // Settings
    float4x32 gamma;
    float4x32 a0;
    float4x32 epsilon;
    float4x32 beta;
    float4x32 alpha;
    float4x32 delta;
    // State
	float4x32 s_n;
    // Outputs
    float4x32 fb_out;
public:
	pirkle_pole_lp_diode_simd_t(void) {
        // Inputs
        fb_in = zeros;
        // Settings
        gamma = zeros;
        a0 = zeros;
        epsilon = zeros;
        beta = zeros;
        alpha = zeros;
        delta = zeros;
        // State
        s_n = zeros;
        // Outputs
        fb_out = zeros;
	}
	void reset(void) {
        // Inputs
        fb_in = zeros;
        // Settings
        gamma = zeros;
        a0 = zeros;
        epsilon = zeros;
        beta = zeros;
        alpha = zeros;
        delta = zeros;
        // State
        s_n = zeros;
        // Outputs
        fb_out = zeros;
	}
	inline float4x32 tick(float4x32 input) {
        float4x32 sum_1 = delta*fb_in + s_n;
        fb_out = sum_1*beta;
		float4x32 sum_0 = gamma*input + fb_in + epsilon*fb_out;
        float4x32 sum_2 = a0*sum_0 - s_n;
        float4x32 sum_3 = alpha*sum_2 + s_n;
        float4x32 sum_4 = sum_3 + alpha*sum_2;
		s_n = sum_4;
        return sum_3;
	}
};

class pirkle_pole_hp_simd_t {
public:
    float4x32 s_n;
public:
    pirkle_pole_hp_simd_t(void) {
        s_n = zeros;
    }
    void reset(void) {
        s_n = zeros;
    }
    inline float4x32 tick(float4x32 alpha, float4x32 input) {
        float4x32 sum_l = input - s_n;
        float4x32 v_n = alpha*sum_l;
        float4x32 sum_r = v_n + s_n;
        s_n = v_n + sum_r;
        return input - sum_r;
    }
};

class pirkle_pole_sv_simd_t {
public:
    float4x32 s_n;
public:
    pirkle_pole_sv_simd_t(void) {
        s_n = zeros;
    }
    void reset(void) {
        s_n = zeros;
    }
    inline float4x32 tick(float4x32 alpha, float4x32 input) {
        float4x32 v_n = alpha*input;
        float4x32 sum_r = v_n + s_n;
        s_n = v_n + sum_r;
        return sum_r;
    }
    inline float4x32 tick_sat(float4x32 alpha, float4x32 input) {
        float4x32 v_n = alpha*input;
        float4x32 sum_r = v_n + s_n;
        sum_r[0] = 5.0f*tanh_lookup(0.2f*sum_r[0]);
        sum_r[1] = 5.0f*tanh_lookup(0.2f*sum_r[1]);
        s_n = v_n + sum_r;
        return sum_r;
    }
};

class ff_comb_t {
public:
    TJBox_Float32 g;
    TJBox_Float32 M;
    class circular_buffer_t *delay;
public:
    ff_comb_t(void) {
        g = 0.0;
        M = 0.0;
        delay = new circular_buffer_t();
    }
    ~ff_comb_t(void) {
        delete delay;
    }
    void reset(void) {
        g = 0.0;
        M = 0.0;
        delay->clear();
    }
    inline float4x32 tick(float4x32 input) {
        float4x32 output = {0.0, 0.0, 0.0, 0.0};
        float4x32 g_vec = {g, g, g, g};
        output = (input + g_vec*delay->delayed(M))/(ones + g_vec);
        delay->pushSample(input);
        delay->sync();
        return output;
    }
};

class fb_comb_plus_t {
public:
    TJBox_Float32 g;
    TJBox_Float32 M;
    class circular_buffer_t *delay;
public:
    fb_comb_plus_t(void) {
        g = 0.0;
        M = 0.0;
        delay = new circular_buffer_t();
    }
    ~fb_comb_plus_t(void) {
        delete delay;
    }
    void reset(void) {
        g = 0.0;
        M = 0.0;
        delay->clear();
    }
    inline float4x32 tick(float4x32 input) {
        float4x32 output = {0.0, 0.0, 0.0, 0.0};
        float4x32 g_vec = {g, g, g, g};
        output = (input + g_vec*delay->delayed(M));
        delay->pushSample(output);
        delay->sync();
        output /= (ones + g_vec);
        return output;
    }
};

class fb_comb_minus_t {
public:
    TJBox_Float32 g;
    TJBox_Float32 M;
    class circular_buffer_t *delay;
public:
    fb_comb_minus_t(void) {
        g = 0.0;
        M = 0.0;
        delay = new circular_buffer_t();
    }
    ~fb_comb_minus_t(void) {
        delete delay;
    }
    void reset(void) {
        g = 0.0;
        M = 0.0;
        delay->clear();
    }
    inline float4x32 tick(float4x32 input) {
        float4x32 output = {0.0, 0.0, 0.0, 0.0};
        float4x32 g_vec = {g, g, g, g};
        output = (input - g_vec*delay->delayed(M));
        delay->pushSample(output);
        delay->sync();
        output /= (ones + g_vec);
        return output;
    }
};

class resonator_t {
private:
    float4x32 fConst0;
    float4x32 fConst1;
    float4x32 fConst2;
    float4x32 fVec0[3];
    float4x32 fRec0[3];
    int system_sample_rate_prev;
    TJBox_Float32 res_prev;
    TJBox_Float32 freq_prev;
public:
    resonator_t() : system_sample_rate_prev(-1), res_prev(-1.0f), freq_prev(-1.0f) {
        for (int i=0; i<3; i++) fVec0[i] = zeros;
        for (int i=0; i<3; i++) fRec0[i] = zeros;
    }
    float4x32 tick(int system_sample_rate, TJBox_Float32 res, TJBox_Float32 freq, float4x32 input) {
        if (res != res_prev || freq != freq_prev || system_sample_rate != system_sample_rate_prev) {
            if (freq > 20000) {
                freq = 20000;
            }
            else if (freq < 20) {
                freq = 20;
            }
            TJBox_Float32 bw = 1.0f*(1.0f - 0.9f*res)*freq;
            if (bw < 58) {
                bw = 58;
            }
            TJBox_Float32 fConst0_single = expf((0 - (bw*3.141592653589793f / system_sample_rate)));
            TJBox_Float32 fConst1_single = (2 * cosf((freq*2*3.141592653589793f / system_sample_rate)));
            TJBox_Float32 fConst2_single = (0.5f * (1 - 0.99f*fConst0_single*fConst0_single));
            float4x32 fConst0_tmp = {fConst0_single, fConst0_single, fConst0_single, fConst0_single};
            float4x32 fConst1_tmp = {fConst1_single, fConst1_single, fConst1_single, fConst1_single};
            float4x32 fConst2_tmp = {fConst2_single, fConst2_single, fConst2_single, fConst2_single};
            fConst0 = fConst0_tmp;
            fConst1 = fConst1_tmp;
            fConst2 = fConst2_tmp;
            system_sample_rate_prev = system_sample_rate;
            res_prev = res;
            freq_prev = freq;
        }
        float4x32 input0 = input;
        float4x32 output0 = {0.0, 0.0, 0.0, 0.0};
        float4x32 fTemp0 = input0;
        fVec0[0] = fTemp0;
        fRec0[0] = ((fConst2 * (fVec0[0] - fVec0[2])) + (fConst0 * ((fConst1 * fRec0[1]) - (fConst0 * fRec0[2]))));
        output0 = fRec0[0];
        // post processing
        fRec0[2] = fRec0[1]; fRec0[1] = fRec0[0];
        fVec0[2] = fVec0[1]; fVec0[1] = fVec0[0];
        return output0;
    }
};

class vcf_t {
private:
    class circular_buffer_t *fm_delay;
    float4x32 dec_output;
    TJBox_Float32 dec_counter;
	// Pirkle Values
    TJBox_Float32 g, k;
	TJBox_Float32 alpha, alpha_4, mult_0, mult_1, mult_2, mult_3, mult_4;
	float4x32 comp_vec, k_vec, alpha_vec, mult_0_vec, mult_1_vec, mult_2_vec, mult_3_vec, mult_4_vec;
    float4x32 alpha_0_vec, beta_2_vec, beta_3_vec;
    float4x32 rho_vec;
    float4x32 SG1_vec, SG2_vec, SG3_vec, SG4_vec, gamma_vec;
    // Peaking Values
    float4x32 peaking_b0_vec;
    float4x32 peaking_b1_vec;
    float4x32 peaking_b2_vec;
    float4x32 peaking_a1_vec;
    float4x32 peaking_a2_vec;
    float4x32 v_prev;
    float4x32 v_prev_prev;
    // Amplitude Modulation
    TJBox_Float32 sin_x;
    // Previous
    int mode_prev;
	TJBox_Float32 freq_prev;
	TJBox_Float32 lp_1_freq_prev;
	TJBox_Float32 hp_1_freq_prev;
	TJBox_Float32 res_prev;
	TJBox_Float32 lp_1_res_prev;
	TJBox_Float32 hp_1_res_prev;
	int system_sample_rate_prev;
	int lp_1_system_sample_rate_prev;
	int hp_1_system_sample_rate_prev;
	// Poles
	pirkle_pole_lp_simd_t *lp_pole_simd_1;
	pirkle_pole_lp_simd_t *lp_pole_simd_2;
	pirkle_pole_lp_simd_t *lp_pole_simd_3;
	pirkle_pole_lp_simd_t *lp_pole_simd_4;
    pirkle_pole_lp_diode_simd_t *diode_pole_simd_1;
    pirkle_pole_lp_diode_simd_t *diode_pole_simd_2;
    pirkle_pole_lp_diode_simd_t *diode_pole_simd_3;
    pirkle_pole_lp_diode_simd_t *diode_pole_simd_4;
    pirkle_pole_hp_simd_t *hp_pole_simd_1;
    pirkle_pole_hp_simd_t *hp_pole_simd_2;
    pirkle_pole_sv_simd_t *sv_pole_simd_1;
    pirkle_pole_sv_simd_t *sv_pole_simd_2;
    pirkle_pole_sv_simd_t *sv_pole_simd_3;
    pirkle_pole_sv_simd_t *sv_pole_simd_4;
    // Combs
    fb_comb_plus_t *fb_comb_plus;
    fb_comb_minus_t *fb_comb_minus;
    // Resonators
    resonator_t *resonator_1;
    resonator_t *resonator_2;
    TJBox_Float32 dual_reso_freq1;
    TJBox_Float32 dual_reso_freq2;
    // Oversampling
    circular_buffer_t *in_samples;
    circular_buffer_t *up_samples;
    circular_buffer_t *filt_samples;
    circular_buffer_t *out_samples;
    oversample_t *oversampler;
    //int oversample_factor;
    // Analog
    float4x32 y_a, y_b, y_c, y_d;
    float4x32 y_d_est;
    float4x32 y_a_prev, y_b_prev, y_c_prev, y_d_prev;
    float4x32 y_a_prev_prev, y_b_prev_prev, y_c_prev_prev, y_d_prev_prev;
    float4x32 tanh_y_a, tanh_y_b, tanh_y_c, tanh_y_d;
    //float4x32 g_vec;
public:
	vcf_t(void);
    ~vcf_t(void);
    float4x32 lp_1(int system_sample_rate, TJBox_Float32 freq, float4x32 input);
    float4x32 hp_1(int system_sample_rate, TJBox_Float32 freq, float4x32 input);
    float4x32 peaking(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, float4x32 input);
	float4x32 tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, int oversample_factor, float4x32 input);
	float4x32 pirkle_f16_tick_simd(int system_sample_rate, bool extra_saturation, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    float4x32 pirkle_diode_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    float4x32 pirkle_sk_lp_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    float4x32 pirkle_sk_hp_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    float4x32 pirkle_sv_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    //float4x32 viking_moog_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    //float4x32 viking_moog_centered_tick_simd(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, int mode, float4x32 input);
    float4x32 frequency_modulation(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, float4x32 input);
    float4x32 ring_modulation(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, float4x32 input);
    float4x32 amplitude_modulation(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, float4x32 input);
    float4x32 bitcrush(int system_sample_rate, TJBox_Float32 freq, TJBox_Float32 res, float4x32 input);
	void reset(void) {
		lp_pole_simd_1->reset();
		lp_pole_simd_2->reset();
		lp_pole_simd_3->reset();
		lp_pole_simd_4->reset();
        hp_pole_simd_1->reset();
        hp_pole_simd_2->reset();
        sv_pole_simd_1->reset();
        sv_pole_simd_2->reset();
        freq_prev = -1;
        res_prev = -1;
        v_prev_prev = zeros;
        v_prev = zeros;
	}
};
