// Enumerate i < j < k < l. One work group handles one left pair
// and 64 consecutive k values. A work item handles at most 182 l values.
// No floating-point atomics, no fast-math flags, no host predictions or labels.
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#pragma OPENCL FP_CONTRACT OFF
#define W 64
__attribute__((reqd_work_group_size(W,1,1)))
__kernel void count4(__global const double *d,
                     __global const uint2 *pairs,
                     const uint n, const uint begin,
                     const double threshold, const double guard,
                     __global uint4 *partial)
{
    const uint lane=get_local_id(0), k=get_global_id(0);
    const uint block=get_group_id(1);
    const uint2 p=pairs[begin+block];
    const uint i=p.s0, j=p.s1;
    uint ni=0, nm=0, np=0, near=0;
    if(k>j && k+1<n) {
        const double base=(d[i]+d[j])+d[k];
        for(uint l=k+1;l<n;++l) {
            const double sum=base+d[l];
            ni+=(uint)(sum>threshold);
            np+=(uint)(sum< -threshold);
            nm+=(uint)(fabs(sum)<=threshold);
            near+=(uint)(fabs(fabs(sum)-threshold)<=guard);
        }
    }
    __local uint4 scratch[W];
    scratch[lane]=(uint4)(ni,nm,np,near);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(uint s=W/2;s>0;s>>=1) {
        if(lane<s) scratch[lane]+=scratch[lane+s];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(!lane) partial[block*get_num_groups(0)+get_group_id(0)]=scratch[0];
}
