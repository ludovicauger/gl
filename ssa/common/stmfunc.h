!--   A collection of useful statement function for use by SSA

!--   For relative humidity calculations
!--   The following needs also parnumc.h + yomnumc.h from OBSPROC

REAL_B :: PTARG, PRHARG, FOEEWMO, FTRH2TD, FOEDWMO

!     Pressure of water vapour at saturation
!     This one is for the WMO definition of saturation, i.e. always
!     with respect to water.
FOEEWMO ( PTARG ) = R2ES*EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES))
FOEDWMO ( PTARG ) = R3LES*PTARG*((R4LES-RTT)/(PTARG-R4LES)**2)*FOEEWMO(PTARG)

! --  Conversion to dew point temperature from relative humidity (0-1)
! --  and temperature. Note the usage of saturation with respect to
! --  water, in conformance with the WMO convention for dissemination
! --  of humidity observations (i.e., in the form of DEWPOINT)

FTRH2TD ( PTARG , PRHARG ) =  &
 &((R3LES*RTT - R4LES*LOG(PRHARG*FOEEWMO (PTARG)/R2ES)) /&
  &(R3LES     -       LOG(PRHARG*FOEEWMO (PTARG)/R2ES)))

!--   Consistent OR-ring of a CMA flagword

INTEGER_M :: INSERT, KVAR,KVAL,KBP
INSERT(KVAR,KVAL,KBP) = IOR(KVAR,ISHFT(KVAL,KBP))

!--   Extract variable#, obstype & codetype from a packed real element
!     in OBS_RAWTABLE (or equivalent)

INTEGER_M :: IGET_VARNO, IGET_OBSTYPE, IGET_CODETYPE

IGET_VARNO(PTARG)    = int(PTARG)/1000000
IGET_OBSTYPE(PTARG)  = mod(int(PTARG)/10000,100)
IGET_CODETYPE(PTARG) = mod(int(PTARG),10000)

!--   Form a single table-entry from (varno, obstype, codetype)-triplet

INTEGER_M :: IFORM_VOC, kv_form_voc, ko_form_voc, kc_form_voc

IFORM_VOC(kv_form_voc, ko_form_voc, kc_form_voc) =&
    &1000000*abs(kv_form_voc) + 10000*ko_form_voc + kc_form_voc


!--   CMA-ptr and body

INTEGER_M :: IGET_CMAPTR, IGET_CMABODYNO

IGET_CMAPTR(PTARG)    = int(PTARG * 0.001_JPRB)
IGET_CMABODYNO(PTARG) = int(mod(PTARG, 1000.0_JPRB))

!--   Flags for LAND obs.

REAL_B :: RSET_LANDOBS
INTEGER_M :: krset_landflag
logical LGET_IS_LANDOBS
INTEGER_M :: IGET_LANDOBS_FLAG

RSET_LANDOBS(krset_landflag, ptarg) = &
    &10000000 * krset_landflag + ptarg

LGET_IS_LANDOBS(ptarg) = ((int(ptarg)/10000000) == 1)
IGET_LANDOBS_FLAG(ptarg) = int(ptarg)/10000000

!--   Distance between two points along the great circle

REAL_B :: distance_angle
REAL_B ::&
    &PCOSLAT1, PSINLAT1, PCOSLON1, PSINLON1,&
    &PCOSLAT2, PSINLAT2, PCOSLON2, PSINLON2

distance_angle(PCOSLAT1, PSINLAT1, PCOSLON1, PSINLON1,&
              &PCOSLAT2, PSINLAT2, PCOSLON2, PSINLON2) =&
    &ACOS(MAX(-_ONE_,MIN(_ONE_,PCOSLAT1*PCOSLAT2*(&
    &PCOSLON1*PCOSLON2 + PSINLON1*PSINLON2 &
    &) + PSINLAT1*PSINLAT2)))
