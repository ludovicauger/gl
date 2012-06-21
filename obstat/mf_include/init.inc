!-------------------------------------------------------------------------------
! Initialisation of intermediate arrays
!-------------------------------------------------------------------------------

  obsdat   = obs%obs_dat
  fgdep    = obs%fg_dep
  andep    = obs%an_dep
  biascor  = obs%bias_cor
  amvp     = obs_amv%p
  amvu     = obs_amv%u
  amvv     = obs_amv%v
  amvff    = obs_amv%ff
  amvdd    = obs_amv%dd
  amvqi    = obs_amv%qi
  amvmodu  = obs_amv%mod_u
  amvmodv  = obs_amv%mod_v
  amvmodff = obs_amv%mod_ff
  amvmoddd = obs_amv%mod_dd
  amvtb    = obs_amv%tb
