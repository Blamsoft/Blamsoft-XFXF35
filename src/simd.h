typedef TJBox_Float32 float4x32 __attribute__((__vector_size__(16)));
typedef TJBox_Int32 int4x32 __attribute__((__vector_size__(16)));
typedef TJBox_UInt32 uint4x32 __attribute__((__vector_size__(16)));

#if (!defined(BLAM_SIMD))
#define BLAM_SIMD 1
const float4x32 zeros = {0.0, 0.0, 0.0, 0.0};
const float4x32 ones = {1.0, 1.0, 1.0, 1.0};
const float4x32 halfs = {0.5, 0.5, 0.5, 0.5};
#endif
