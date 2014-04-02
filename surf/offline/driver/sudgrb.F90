SUBROUTINE SUDCDF
USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUDCDF * - Routine to initialize NetCDF output

!     Purpose.
!     --------
!           Initialize NetCDF output files:

!                o_efl.nc (energy fluxes)
!                o_wat.nc (water balance)
!                o_sus.nc (surface state)
!                o_sub.nc (subsurface state)
!                o_eva.nc (evaporation components)
!                o_cld.nc (cold-season processes)
!                o_fix.nc (fixed climate fields)

!**   Interface.
!     ----------
!        *CALL* *SUDCDF

!     Explicit arguments :
!     --------------------
!        none

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Bart vd HURK (KNMI)

!     Modifications.
!     --------------
!        Original     : 2000-7-14
#endif

USE YOMLUN1S , ONLY : NPOSEFL  ,NPOSSUS   ,NPOSWAT   ,NULOUT &
                    &,NPOSSUB  ,NPOSEVA   ,NPOSCLD   ,NPOSCLM
USE YOMDPHY  , ONLY : NCSS, NLAT     ,NLON
USE YOMLOG1S , ONLY : LACCUMW  ,LRESET    ,CMODID &
                     &,CVERID   ,NACCUR    ,NDIMCDF &
                    &,LWREFL   ,LWRWAT   ,LWRSUB   ,LWRSUS   ,LWREVA &
                    &,LWRCLD   ,LWRCLM
USE YOMLUN1S , ONLY : RMISS
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
IMPLICIT NONE
#include "netcdf.inc"

!Netcdf Interface
INTEGER IDIMID1(1),IDIMID2(2),IDIMID3(3),IDIMID4(4)
CHARACTER*10 CUNITS
CHARACTER*100 CAVER
CHARACTER*14 CASSOC
REAL*4 ZMISS
INTEGER NPOS,IERR,IACCUR,ILUNITS,LNBLNK,ILAVER,NLATID,NLONID,&
     &    NLEVSID,NTIMID,NVARID,NLEVSLID,IDIM,ICASS
     
!Local variables
INTEGER(KIND=JPIM), PARAMETER :: JPNCDF=7
INTEGER(KIND=JPIM) :: IPOS(JPNCDF)
INTEGER(KIND=JPIM) :: J
LOGICAL LPOS(JPNCDF)

ZMISS=RMISS

!* -- open NetCDF files

IF(LWREFL)THEN
  NPOS = NCCRE('o_efl.nc', NCCLOB, IERR)
  NPOSEFL = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_efl.nc OPENED ON UNIT ',NPOSEFL
ENDIF
IF(LWRWAT)THEN
  NPOS = NCCRE('o_wat.nc', NCCLOB, IERR)
  NPOSWAT = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_wat.nc OPENED ON UNIT ',NPOSWAT
ENDIF
IF(LWRSUS)THEN
  NPOS = NCCRE('o_sus.nc', NCCLOB, IERR)
  NPOSSUS = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_sus.nc OPENED ON UNIT ',NPOSSUS
ENDIF
IF(LWRSUB)THEN
  NPOS = NCCRE('o_sub.nc', NCCLOB, IERR)
  NPOSSUB = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_sub.nc OPENED ON UNIT ',NPOSSUB
ENDIF
IF(LWREVA)THEN
  NPOS = NCCRE('o_eva.nc', NCCLOB, IERR)
  NPOSEVA = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_eva.nc OPENED ON UNIT ',NPOSEVA
ENDIF
IF(LWRCLD)THEN
  NPOS = NCCRE('o_cld.nc', NCCLOB, IERR)
  NPOSCLD = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_cld.nc OPENED ON UNIT ',NPOSCLD
ENDIF
IF(LWRCLM)THEN
  NPOS = NCCRE('o_fix.nc', NCCLOB, IERR)
  NPOSCLM = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_fix.nc OPENED ON UNIT ',NPOSCLM
ENDIF
!23456789012345678901234567890123456789012345678901234567890123456789012
IPOS(1)=NPOSEFL
IPOS(2)=NPOSWAT
IPOS(3)=NPOSSUS
IPOS(4)=NPOSSUB
IPOS(5)=NPOSEVA
IPOS(6)=NPOSCLD
IPOS(7)=NPOSCLM

LPOS(1)=LWREFL
LPOS(2)=LWRWAT
LPOS(3)=LWRSUS
LPOS(4)=LWRSUB
LPOS(5)=LWREVA
LPOS(6)=LWRCLD
LPOS(7)=LWRCLM

!* -- output accuracy

IF (NACCUR == 1) THEN
  IACCUR=NCFLOAT
ELSEIF (NACCUR == 2) THEN
  IACCUR=NCDOUBLE
ENDIF

!* -- units of output:
!        LACCUMW = .T. & LRESET = .T. : water budgets in mm/s
!        LACCUMW = .T. & LRESET = .F. : water budgets in mm
!        LACCUMW = .F.                : water budgets in mm/day

IF(LACCUMW) THEN
  IF(LRESET)THEN
    CUNITS='kg/m^2/s'
    CAVER='average over past output interval'
  ELSE
    CUNITS='kg/m^2'
    CAVER='accumulated since start'
  ENDIF
ELSE
  CUNITS='mm/day'
  CAVER='average over past model timestep'
ENDIF
ILUNITS=LNBLNK(CUNITS)
ILAVER=LNBLNK(CAVER)

!* -- create dimensions

DO J=1,JPNCDF
  IF(LPOS(J))THEN
    NPOS=IPOS(J)
    IF(NDIMCDF == 2)THEN
      NLATID = NCDDEF(NPOS, 'y', NLAT, IERR)
      NLONID = NCDDEF(NPOS, 'x', NLON, IERR)
    ELSE
      NLONID = NCDDEF(NPOS, 'x', NLON, IERR)
      NLATID = NLONID
    ENDIF
    IF(NPOS == NPOSSUB .OR. NPOS == NPOSCLM .OR. NPOS == NPOSWAT )THEN
      NLEVSID = NCDDEF(NPOS, 'nlevs', NCSS, IERR)
    ENDIF
    IF (NPOS .NE. NPOSCLM) THEN
      NTIMID = NCDDEF(NPOS, 'time', NCUNLIM, IERR)
    ENDIF
  

!* -- create variables

!     latitude
    IDIMID1(1) = NLATID
    NVARID = NCVDEF (NPOS, 'lat', NCDOUBLE, 1, IDIMID1, IERR)
    CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 13,'degrees_north', IERR)
    CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 8,'latitude', IERR)

!     longitude
    IDIMID1(1) = NLONID
    NVARID = NCVDEF (NPOS, 'lon', NCDOUBLE, 1, IDIMID1, IERR)
    CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 12,'degrees_east', IERR)
    CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 9,'longitude', IERR)

!     Grid masks
    IF(NDIMCDF == 1)THEN
      IDIMID1(1) = NLONID
      NVARID = NCVDEF (NPOS, 'Grid_Mask_x', NCLONG,1,IDIMID1,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'X', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 43,&
       &'Mask for plotting on a square grid: x-index', IERR)
      NVARID = NCVDEF (NPOS, 'Grid_Mask_y', NCLONG,1,IDIMID1,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'Y', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 43,&
       &'Mask for plotting on a square grid: y-index', IERR)
    ENDIF

!     soil levels
    IF(NPOS == NPOSSUB .OR. NPOS == NPOSCLM .OR. NPOS == NPOSWAT )THEN
      IDIMID1(1) = NLEVSID
      NLEVSLID = NCVDEF (NPOS, 'nlevs', NCDOUBLE,1,IDIMID1, IERR)
      CALL NCAPTC (NPOS, NLEVSLID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,&
     &            'soil level centre', IERR)
!      CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,&
!       &'soil level bottom', IERR)
    ENDIF

    IF(NPOS .NE. NPOSCLM) THEN
!     time
      IDIMID1(1) = NTIMID
      NVARID = NCVDEF (NPOS, 'time', NCDOUBLE, 1, IDIMID1, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 7,'seconds', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
     &'Time in seconds', IERR)
      CALL NCAPTC (NPOS, NVARID, 'Time_label', NCCHAR, 24,&
     &'Start of output interval', IERR)

!     day
!        IDIMID1(1) = NTIMID
!        NVARID = NCVDEF (NPOS, 'day', NCDOUBLE, 1, IDIMID1, IERR)
!        CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,
!     +            'decimal day', IERR)
!        CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,
!     +            'days_since_start', IERR)

!     timestep
      IDIMID1(1) = NTIMID
      NVARID = NCVDEF (NPOS, 'timestp', NCLONG, 1, IDIMID1, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 15,&
     &'model time step', IERR)
      CALL NCAPTC (NPOS, NVARID, 'Time_label', NCCHAR, 24,&
     &'Start of output interval', IERR)
    ENDIF
    
!     model identification
    CALL NCAPTC (NPOS, NCGLOBAL, 'modelID', NCCHAR, 20,CMODID, IERR)
!     run version
    CALL NCAPTC (NPOS, NCGLOBAL, 'versionID', NCCHAR, 20,CVERID, IERR)
!     model startup
    CALL NCAPT (NPOS, NCGLOBAL, 'start_day', NCLONG, 1,NINDAT, IERR)
    CALL NCAPT (NPOS, NCGLOBAL, 'start_hour', NCLONG, 1,NSSSSS, IERR)
!     sign convention
    CALL NCAPTC (NPOS, NCGLOBAL, 'SurfSgn_convention', NCCHAR, 12,&
     &'Mathematical', IERR)

    IF(NDIMCDF == 2)THEN
      IDIMID3(1) = NLONID
      IDIMID3(2) = NLATID
      IDIMID3(3) = NTIMID
      IDIM=3
      ICASS=8
      CASSOC='time y x'
    ELSE
      IDIMID3(1)=NLONID
      IDIMID3(2)=NTIMID
      IDIM=2
      ICASS=6
      CASSOC='time x'
    ENDIF

!* -- Surface energy balance
!******************************************************************

    IF(NPOS == NPOSEFL)THEN

!     Net shortwave
      NVARID = NCVDEF (NPOS, 'SWnet', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
       &'Net shortwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Net longwave
      NVARID = NCVDEF (NPOS, 'LWnet', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Net longwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Latent heat flux
      NVARID = NCVDEF (NPOS, 'Qle', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Average latent heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Sensible heat flux
      NVARID = NCVDEF (NPOS, 'Qh', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,&
       &'Average sensible heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Soil heat flux
      NVARID = NCVDEF (NPOS, 'Qg', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Average soil heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Soil freezing flux
      NVARID = NCVDEF (NPOS, 'Qf', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Average soil fusion flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Soil heat content change
      NVARID = NCVDEF (NPOS, 'DelSoilHeat', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 32,&
       &'Average soil heat content change', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Snow heat content change
      NVARID = NCVDEF (NPOS, 'DelColdCont', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 32,&
       &'Average snow heat content change', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF


!* -- Surface water balance
!******************************************************************

    ELSEIF(NPOS == NPOSWAT)THEN

!* -- snowfall rate
      NVARID = NCVDEF (NPOS, 'Snowf', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,&
       &'Snowfall rate', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- rainfall rate
      NVARID = NCVDEF (NPOS, 'Rainf', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,&
       &'Rainfall rate', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- evapotranspiration rate
      NVARID = NCVDEF (NPOS, 'Evap', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Total evapotranspiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- surface runoff
      NVARID = NCVDEF (NPOS, 'Qs', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
       &'Surface runoff', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Subsurface runoff
      NVARID = NCVDEF (NPOS, 'Qsb', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
       &'Subsurface runoff', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Snowmelt
      NVARID = NCVDEF (NPOS, 'Qsm', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 8,'Snowmelt', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Soil water storage change
      NVARID = NCVDEF (NPOS, 'DelSoilMoist', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
       &'Soil water storage change', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Snow water storage change
      NVARID = NCVDEF (NPOS, 'DelSWE', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
       &'Snow water storage change', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- interception water storage change
      NVARID = NCVDEF (NPOS, 'DelIntercept', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
       &'Interception storage change', IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)
     
!* -- surface state variables
!******************************************************************

    ELSEIF(NPOS  ==  NPOSSUS)THEN

!* -- Snow temperature
      NVARID = NCVDEF (NPOS, 'SnowT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'Snow temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Average vegetation temperature
      NVARID = NCVDEF (NPOS, 'VegT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 32,&
       &'Skin temperature low vegetation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Bare ground temperature
      NVARID = NCVDEF (NPOS, 'BaresoilT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,&
       &'Skin temperature bare soil', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Average surface temperature
      NVARID = NCVDEF (NPOS, 'AvgSurfT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
       &'Average surface temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Surface radiative temperature
      NVARID = NCVDEF (NPOS, 'RadT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,&
       &'Surface radiative temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Albedo
      NVARID = NCVDEF (NPOS, 'Albedo', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
       &'Average albedo', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Snow water
      NVARID = NCVDEF (NPOS, 'SWE', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
       &'Snow water equivalent', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Surface water storage
! NOT PRESENT IN THE MODEL
!      NVARID = NCVDEF (NPOS, 'SurfStor', IACCUR, 3, IDIMID3, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,
!     +            'kg/m^2', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,
!     +            'Surface water storage', IERR)

!* -- sub-surface state variables
!******************************************************************

    ELSEIF(NPOS  ==  NPOSSUB)THEN
!     soil temperature
      IF(NDIMCDF == 2)THEN
        IDIMID4(1) = NLONID
        IDIMID4(2) = NLATID
        IDIMID4(3) = NLEVSID
        IDIMID4(4) = NTIMID
        IDIM=4
        ICASS=14
        CASSOC='time nlevs y x'
      ELSE
        IDIMID4(1) = NLONID
        IDIMID4(2) = NLEVSID
        IDIMID4(3) = NTIMID
        IDIM=3
        ICASS=12
        CASSOC='time nlevs x'
      ENDIF
      NVARID = NCVDEF (NPOS, 'SoilTemp', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'soil temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     soil water content
      NVARID = NCVDEF (NPOS, 'SoilMoist', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'soil moisture content per layer', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     liquid soil water content
      NVARID = NCVDEF (NPOS, 'LSoilMoist', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 49,&
       &'diagnostic liquid soil moisture content per layer',&
       &IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

      IF(NDIMCDF == 2)THEN
        IDIMID3(1) = NLONID
        IDIMID3(2) = NLATID
        IDIMID3(3) = NTIMID
        IDIM=3
        ICASS=8
        CASSOC='time y x'
      ELSE
        IDIMID3(1)=NLONID
        IDIMID3(2)=NTIMID
        IDIM=2
        ICASS=6
        CASSOC='time x'
      ENDIF

!     soil wetness
      NVARID = NCVDEF (NPOS, 'SoilWet', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
       &'Total soil wetness',  IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- evaporation components
!******************************************************************

    ELSEIF(NPOS  ==  NPOSEVA)THEN

!* -- Interception evaporation
      NVARID = NCVDEF (NPOS, 'ECanop', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Interception evaporation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Vegetation evaporation
      NVARID = NCVDEF (NPOS, 'TVeg', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Vegetation transpiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Bare soil evaporation
      NVARID = NCVDEF (NPOS, 'ESoil', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
       &'Bare soil evaporation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- Evaporation from surface water storage
! NOT PRESENT IN THE MODEL
!      NVARID = NCVDEF (NPOS, 'EWater', IACCUR, 3, IDIMID3, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 7,
!     +            'kg/m^2s', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,
!     +            'Open Water evaporation', IERR)

!* -- Root zone soil moisture
      NVARID = NCVDEF (NPOS, 'RootMoist', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
       &'Root zone soil moisture', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Canopy interception
      NVARID = NCVDEF (NPOS, 'CanopInt', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
       &'Canopy interception depth', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Snow sublimation
      NVARID = NCVDEF (NPOS, 'SubSnow', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'Snow sublimation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- cold season processes
!******************************************************************

    ELSEIF(NPOS  ==  NPOSCLD)THEN

!* -- Snow covered fraction of grid cell
      NVARID = NCVDEF (NPOS, 'SnowFrac', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,&
       &'Snow covered gridbox fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Ice covered fraction of grid cell
      NVARID = NCVDEF (NPOS, 'IceFrac', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 28,&
       &'Ice covered gridbox fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Sea ice thickness
! JUST A MODEL CONSTANT
!          NVARID = NCVDEF (NPOS, 'IceT', IACCUR, 3, IDIMID3, IERR)
!          CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,
!     +            'm', IERR)
!          CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,
!     +            'Sea ice thickness', IERR)

!* -- Frozen soil depth
      NVARID = NCVDEF (NPOS, 'Fdepth', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
       &'Frozen soil depth', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Depth to soil thaw
      NVARID = NCVDEF (NPOS, 'Tdepth', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
       &'Depth to soil thaw', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Snow albedo
      NVARID = NCVDEF (NPOS, 'SAlbedo', IACCUR, IDIM,IDIMID3,IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 11,'Snow albedo', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Snow depth
      NVARID = NCVDEF (NPOS, 'SnowDepth', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
       &'Depth of snow layer', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF


!* -- Fixed climate fields
!******************************************************************

    ELSE IF (NPOS == NPOSCLM ) THEN
    
!* -- Soil depth
      IF(NDIMCDF == 2)THEN
        IDIMID3(1) = NLONID
        IDIMID3(2) = NLATID
        IDIMID3(3) = NLEVSID
        IDIM=3
        ICASS=9
        CASSOC='nlevs y x'
      ELSE
        IDIMID3(1) = NLONID
        IDIMID3(2) = NLEVSID
        IDIM=2
        ICASS=7
        CASSOC='nlevs x'
      ENDIF
      NVARID = NCVDEF (NPOS, 'SoilDepth', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
       &'Depth of snow layer', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Field capacity
      NVARID = NCVDEF (NPOS, 'M_fieldcap', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m3/m3', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
       &'Field capacity', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Wilting point
      NVARID = NCVDEF (NPOS, 'M_wilt', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m3/m3', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,&
       &'Wilting point', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Porosity
      NVARID = NCVDEF (NPOS, 'M_sat', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m3/m3', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Saturated soil moisture content', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

    ENDIF

!* -- return to data mode
!******************************************************************
    CALL NCENDF(NPOS, IERR)
  ENDIF
ENDDO

RETURN
END SUBROUTINE SUDCDF
