Interface
Subroutine rttov_check_temp( &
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
      & temp0,    temp1,    temp2,    &
      & temp0_tl, temp1_tl, temp2_tl, &
      & temp0_ad, temp1_ad, temp2_ad, &
      & temp0_k,  temp1_k,  temp2_k   &
      & )    
  Use parkind1
  Use rttov_types
  Use rttov_const
  Implicit None
  Integer(Kind=jpim),       Intent(in)    :: nprofiles                    
  Integer(Kind=jpim),       Intent(in)    :: nchannels                    
  Integer(Kind=jpim),       Intent(in)    :: channels       (nchannels)   
  Logical,                  Intent(in)    :: addsolar
  Logical,                  Intent(in)    :: addaerosl                    
  Logical,                  Intent(in)    :: addclouds                    
  Logical,                  Intent(in)    :: addinterp                    
  Integer(Kind=jpim),       Intent(in)    :: nlevels
  Type(rttov_coef),         Intent(in)    :: coef                         
  Type(rttov_coef_scatt_ir),Intent(in)    :: coef_scatt_ir                
  Type(rttov_optpar_ir),    Intent(in)    :: optp                         
  Integer(Kind=jpim),       Intent(out)   :: errorstatus 
  Integer(Kind=jpim),       Intent(in)    :: asw
  Type(rttov_temp),                 Pointer, Optional :: temp0, temp0_tl, temp0_ad, temp0_k
  Type(rttov_temp),  Intent(inout), Target,  Optional :: temp1, temp1_tl, temp1_ad, temp1_k
  Type(rttov_temp),  Intent(inout), Target,  Optional :: temp2, temp2_tl, temp2_ad, temp2_k
End Subroutine
End Interface
