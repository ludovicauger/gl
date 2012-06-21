Interface
Subroutine rttov_alloc_temp( &
      & errorstatus,     &
      & nprofiles,       &
      & nchannels,       &
      & channels,        &
      & addinterp,       &
      & nlevels,         &
      & coef,            &
      & coef_scatt_ir,   &
      & optp,            &
      & addsolar,        &
      & addaerosl,       &
      & addclouds,       &
      & asw,             &
      & temp,            &
      & temp_tl,         &
      & temp_ad,         &
      & temp_k )    
  Use parkind1
  Use rttov_types
  Use rttov_const
  Implicit None
  Integer(Kind=jpim),         Intent(in)    :: nprofiles                    
  Integer(Kind=jpim),         Intent(in)    :: nchannels                    
  Integer(Kind=jpim),         Intent(in)    :: channels(nchannels)   
  Logical,                    Intent(in)    :: addsolar
  Logical,                    Intent(in)    :: addaerosl                    
  Logical,                    Intent(in)    :: addclouds                    
  Logical,                    Intent(in)    :: addinterp                    
  Integer(Kind=jpim),         Intent(in)    :: nlevels
  Type(rttov_coef),           Intent(in)    :: coef                         
  Type(rttov_coef_scatt_ir),  Intent(in)    :: coef_scatt_ir                
  Type(rttov_optpar_ir),      Intent(in)    :: optp                         
  Integer(Kind=jpim),         Intent(out)   :: errorstatus 
  Type(rttov_temp), Optional, Intent(inout) :: temp, temp_tl, temp_ad, temp_k
  Integer(Kind=jpim),         Intent(in)    :: asw
End Subroutine
End Interface
