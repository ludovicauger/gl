Subroutine rttov_init_predictor( predictors )

Use rttov_types
Use parkind1
Implicit None


Type(predictors_type), Intent(inout) :: predictors

!INTF


    If( Associated( predictors % mixedgas ) ) &
      predictors % mixedgas        = 0._jprb
    If( Associated( predictors % watervapour ) ) &
      predictors % watervapour     = 0._jprb
    If( Associated( predictors % ozone ) ) &
      predictors % ozone           = 0._jprb
    If( Associated( predictors % wvcont ) ) &
      predictors % wvcont          = 0._jprb
    If( Associated( predictors % co2 ) ) &
      predictors % co2             = 0._jprb
    If( Associated( predictors % n2o ) ) &
      predictors % n2o             = 0._jprb
    If( Associated( predictors % co ) ) &
      predictors % co              = 0._jprb
    If( Associated( predictors % ch4 ) ) &
      predictors % ch4             = 0._jprb
    If( Associated( predictors % clw ) ) &
      predictors % clw             = 0._jprb
    If( Associated( predictors % mixedgas_sun ) ) &
      predictors % mixedgas_sun    = 0._jprb
    If( Associated( predictors % watervapour_sun ) ) &
      predictors % watervapour_sun = 0._jprb
    If( Associated( predictors % ozone_sun ) ) &
      predictors % ozone_sun       = 0._jprb
    If( Associated( predictors % wvcont_sun ) ) &
      predictors % wvcont_sun      = 0._jprb
    If( Associated( predictors % co2_sun ) ) &
      predictors % co2_sun         = 0._jprb
    If( Associated( predictors % n2o_sun ) ) &
      predictors % n2o_sun         = 0._jprb
    If( Associated( predictors % co_sun ) ) &
      predictors % co_sun          = 0._jprb
    If( Associated( predictors % ch4_sun ) ) &
      predictors % ch4_sun         = 0._jprb


End Subroutine
