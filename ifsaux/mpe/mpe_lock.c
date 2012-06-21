#include "./include/vpp_mplib.h"
#include "./include/Header.h"
void mpe_lock_(int *lockid, int *status)
{
*status = VPP_SemWait(0,*lockid);
}
