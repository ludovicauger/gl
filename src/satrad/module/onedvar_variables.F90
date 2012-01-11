module onedvar_variables

  use mod_cparam, only: jpnsat
  
  use rttov_types, only: rttov_coef, rttov_scatt_coef

  type (rttov_coef)      , target :: coef_rttov (jpnsat)         ! coefficients 
  type (rttov_scatt_coef), target :: coef_scatt (jpnsat)         ! coefficients 
    
end module onedvar_variables
