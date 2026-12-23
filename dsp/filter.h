/*
 * filter.h
 *
 * Copyright (c) 2018 Disi A
 * 
 * Author: Disi A
 * Email: adis@live.cn
 *  https://www.mathworks.com/matlabcentral/profile/authors/3734620-disi-a
 */
#ifndef LUNA_EXTERNAL_filter_h
#define LUNA_EXTERNAL_filter_h

#if __cplusplus
extern "C"{
#endif

#define DOUBLE_PRECISION 1

#if DOUBLE_PRECISION
#define FTR_PRECISION double
//#if defined(_WIN32) || defined(__ZEPHYR__)
#define MY_PI 3.141592653589793238462643383279502884197163993751
//#endif
#else
#define FTR_PRECISION float
//#if defined(_WIN32) || defined(__ZEPHYR__)
#define MY_PI 3.1415927f
//#endif
#endif

FTR_PRECISION softmax(FTR_PRECISION* data, int size, int target_ind);

// Output should be pre-allocated which has the same(or larger) size as the input.
void spike_filter_upward(FTR_PRECISION * input, int size, FTR_PRECISION * output, FTR_PRECISION strength);

#if __cplusplus
}
#endif

#endif /* filter_h */
