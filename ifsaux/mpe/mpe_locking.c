#ifdef FUJITSU

void mpe_lock_(int *lockid, int *status)
{
  *status = VPP_SemWait(0,*lockid);
}

void mpe_unlock_(int *lockid,int *status)
{
  *status = VPP_SemPost(0,*lockid);
}

#else

void mpe_lock_(int *lockid, int *status)
{
  *status = 0;
}

void mpe_unlock_(int *lockid,int *status)
{
  *status = 0;
}
#endif

