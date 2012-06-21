SUBROUTINE antenna_correct(satid,inst,chn,fov,btemp,err)

  USE parkind1
  USE mod_antenna_correct

  IMPLICIT NONE

  ! subroutine arguments

  INTEGER (KIND=JPIM) :: satid
  INTEGER (KIND=JPIM) :: inst
  INTEGER (KIND=JPIM) :: chn
  INTEGER (KIND=JPIM) :: fov
  REAL (KIND=JPRB)    :: btemp
  INTEGER (KIND=JPIM) :: err

  ! local variables

  REAL (KIND=JPRB)    :: C2v, C1v3, a, b, radiance
  REAL (KIND=JPRB)    :: eff_space, eff_earth, eff_platf, spacerad


  IF ((satid.EQ.784 .OR. SATID.EQ.4) .AND. inst.EQ.3) THEN    !AQUA/METOP AMSU-A

    C2v        = amsua_C2v(chn);
    C1v3       = amsua_C1v3(chn);
    b          = amsua_bandcor1(chn);
    a          = amsua_bandcor2(chn);
    eff_space  = amsua_eff_space(fov,chn)
    eff_earth  = amsua_eff_earth(fov,chn)
    eff_platf  = amsua_eff_platf(fov,chn)
    spacerad   = amsua_spacerad(chn)

  ELSE IF (satid.EQ.4 .AND. inst.EQ.11) THEN     !METOP/MHS

    C2v        = mhs_C2v(chn)
    C1v3       = mhs_C1v3(chn)
    b          = mhs_bandcor1(chn);
    a          = mhs_bandcor2(chn);
    eff_space  = mhs_eff_space(fov,chn)
    eff_earth  = mhs_eff_earth(fov,chn)
    eff_platf  = mhs_eff_platf(fov,chn)
    spacerad   = mhs_spacerad(chn)

  ELSE
    PRINT *, 'antenna_correct(): satid / instrument id not supported',satid,inst
    err = 1
    RETURN
  ENDIF

  ! convert brightness temperature to radiance
  btemp = (a * btemp) + b
  radiance = C1v3 / (exp(C2v/btemp) - 1.)

  !"Apply antenna corrections
  ! We have values for the efficiency with which the antenna sees
  ! the earth, the spacecraft, and space for each scan position.
  ! Assume radiance from the spacecraft is the same as from the
  ! earth (i.e. reflecting) and then adjust the antenna-observed
  ! radiance to the value we expect from the earth alone." (AAPP)

  radiance = ( radiance - eff_space*spacerad ) / ( eff_earth + eff_platf )

  ! convert radiance to brightness temperature

  btemp = C2v / log(C1v3/radiance + 1.)
  btemp = (btemp - b) / a

  RETURN

END SUBROUTINE
