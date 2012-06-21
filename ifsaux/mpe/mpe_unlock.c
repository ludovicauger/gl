#include "./include/vpp_mplib.h"
#include "./include/Header.h"
void mpe_unlock_(int *lockid,int *status)
{
*status = VPP_SemPost(0,*lockid);
}
