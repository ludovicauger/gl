SUBROUTINE SUPCDF
USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUPCDF * - Routine to initialize prognostic NetCDF output

!     Purpose.
!     --------
!           Initialize NetCDF outputfile o_gg.nc
!           Initialize NetCDF outputfile o_ocp.nc

!**   Interface.
!     ----------
!        *CALL* *SUPCDF

!        Explicit arguments :
!        --------------------
!        none

!     Method.
!     -------
!        Fields are stored in the model as NLON NLAT NLEVS TIME
!        and written to the NetCDF file in reverse order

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
!        Y. Takaya (ECMWF) add ocean mixed layer model part
#endif

USE YOMLUN1S , ONLY : NPOSGG   ,NPOSOCP  ,NULOUT   ,RMISS
USE YOMDPHY  , ONLY : NCSS, NLAT     ,NLON, NCOM
USE YOMLOG1S , ONLY : CMODID   ,CVERID   ,NACCUR   ,NDIMCDF,LWRGG, LWROCP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOESOIL1S, ONLY : RDAW

IMPLICIT NONE
#include "netcdf.inc"

!* Netcdf Interface
INTEGER NPOS,IACCUR,NLATID,NLONID,NLATI,NLONI,NLEVSI,NLEVSID,NTIMID,&
     &    IERR,NVARID,NLEVSLID,IDIM,ICASS
INTEGER IDIMID1(1),IDIMID2(2),IDIMID3(3),IDIMID4(4),ISTART1(1),ICOUNT1(1)
REAL*4 ZMISS
CHARACTER*14 CASSOC

!* Local variables
INTEGER(KIND=JPIM), PARAMETER :: JPNCDF=2 
INTEGER(KIND=JPIM) :: IPOS(JPNCDF)
INTEGER(KIND=JPIM) :: J
LOGICAL LPOS(JPNCDF)

ZMISS=RMISS

!* -- open NetCDF file

IF(LWRGG)THEN
  NPOS = NCCRE('o_gg.nc', NCCLOB, IERR)
  NPOSGG = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_gg.nc OPENED ON UNIT ',NPOSGG
ENDIF

IF(LWROCP)THEN                                                   !KPP
  NPOS = NCCRE('o_ocp.nc', NCCLOB, IERR)                         !KPP
  NPOSOCP = NPOS                                                 !KPP
  WRITE(NULOUT,*)'NETCDF-FILE o_ocp.nc OPENED ON UNIT ',NPOSOCP  !KPP
ENDIF

IPOS(1)=NPOSGG
IPOS(2)=NPOSOCP
LPOS(1)=LWRGG
LPOS(2)=LWROCP

!* -- output accuracy

IF (NACCUR == 1) THEN
  IACCUR=NCFLOAT
ELSEIF (NACCUR == 2) THEN
  IACCUR=NCDOUBLE
ENDIF

!* -- create dimensions

DO J=1,JPNCDF

  IF(LPOS(J))THEN
  NPOS=IPOS(J)

  NLATI=NLAT
  NLONI=NLON
  IF(NPOS == NPOSGG) THEN
    NLEVSI=NCSS
  ELSEIF(NPOS == NPOSOCP ) THEN
    NLEVSI=NCOM+1
  ENDIF
  IF(NDIMCDF == 2)THEN
    NLATID = NCDDEF(NPOS, 'y', NLATI, IERR)
    NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
  ELSE
    NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
    NLATID = NLONID
  ENDIF
  NLEVSID = NCDDEF(NPOS, 'nlevs', NLEVSI, IERR)
  NTIMID = NCDDEF(NPOS, 'time', NCUNLIM, IERR)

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
    NVARID = NCVDEF (NPOS, 'Grid_Mask_x', NCLONG, 1, IDIMID1, IERR)
    CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'X', IERR)
    CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 43,&
     &'Mask for plotting on a square grid: x-index', IERR)
    NVARID = NCVDEF (NPOS, 'Grid_Mask_y', NCLONG, 1, IDIMID1, IERR)
    CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'Y', IERR)
    CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 43,&
     &'Mask for plotting on a square grid: y-index', IERR)
  ENDIF

  IF(NPOS==NPOSGG) THEN
!     soil levels
    IDIMID1(1) = NLEVSID
    NLEVSLID = NCVDEF (NPOS, 'nlevs', NCDOUBLE, 1, IDIMID1, IERR)
    CALL NCAPTC (NPOS, NLEVSLID, 'units', NCCHAR, 1,'m', IERR)
!        CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,
!       +            'soil level centre', IERR)
    CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,&
     &'soil level bottom', IERR)
  ENDIF

!     time
  IDIMID1(1) = NTIMID
  NVARID = NCVDEF (NPOS, 'time', NCDOUBLE, 1, IDIMID1, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 7,'seconds', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'Time in seconds', IERR)
  CALL NCAPTC (NPOS, NVARID, 'Time_label', NCCHAR, 24,&
   &'Start of output interval', IERR)

!     day
!      IDIMID1(1) = NTIMID
!      NVARID = NCVDEF (NPOS, 'day', NCDOUBLE, 1, IDIMID1, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,
!     +            'decimal day', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,
!     +            'days_since_start', IERR)

!     timestep
  IDIMID1(1) = NTIMID
  NVARID = NCVDEF (NPOS, 'timestp', NCLONG, 1, IDIMID1, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 15,'model time step', IERR)
  CALL NCAPTC (NPOS, NVARID, 'Time_label', NCCHAR, 24,&
   &'Start of output interval', IERR)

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


!* -- Land model prognostic output
!******************************************************************

  IF(NPOS==NPOSGG) THEN

!     skin temperature
  IF(NDIMCDF == 2)THEN
    IDIMID3(1) = NLONID
    IDIMID3(2) = NLATID
    IDIMID3(3) = NTIMID
    IDIM=3
    CASSOC='time y x'
    ICASS=8
  ELSE
    IDIMID3(1) = NLONID
    IDIMID3(2) = NTIMID
    IDIM=2
    CASSOC='time x'
    ICASS=6
  ENDIF
  NVARID = NCVDEF (NPOS, 'AvgSurfT', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
   &'average skin temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

!     skin depth
  NVARID = NCVDEF (NPOS, 'CanopInt', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
   &'interception layer depth', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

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
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'soil temperature', IERR)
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

!     sea ice temperature
  NVARID = NCVDEF (NPOS, 'icetemp', IACCUR, IDIM, IDIMID4, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
   &'sea ice temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

!     snow water equivalent
  IF(NDIMCDF == 2)THEN
    IDIM=3
    CASSOC='time y x'
    ICASS=8
  ELSE
    IDIM=2
    CASSOC='time x'
    ICASS=6
  ENDIF
  NVARID = NCVDEF (NPOS, 'SWE', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
   &'snow mass water eq', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

!     snow temperature
  NVARID = NCVDEF (NPOS, 'SnowT', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'snow temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

!     snow albedo
  NVARID = NCVDEF (NPOS, 'SAlbedo', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 11,'snow albedo', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

!     snow density
  NVARID = NCVDEF (NPOS, 'snowdens', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m3', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,'snow density', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF
  
!* < ENDUTRA 

! lake ice temperature
  NVARID = NCVDEF (NPOS, 'TLICE', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,'lake ice temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

! lake mean water temperature
    NVARID = NCVDEF (NPOS, 'TLMNW', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,'lake mean water temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

! lake mixed layer temperature
    NVARID = NCVDEF (NPOS, 'TLWML', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 28,'lake mixed layer temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF

! lake bottom temperature 
    NVARID = NCVDEF (NPOS, 'TLBOT', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,'lake bottom temperature', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF
  
! lake temperature shape factor 
    NVARID = NCVDEF (NPOS, 'TLSF', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,'lake temperature shape factor', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF
  
!  lake ice thickness 
    NVARID = NCVDEF (NPOS, 'HLICE', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,'lake ice thickness', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF
 
! lake mixed layer thickness 
    NVARID = NCVDEF (NPOS, 'HLML', IACCUR, IDIM, IDIMID3, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,'lake mixed layer thickness', IERR)
  CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
  IF(IACCUR == NCFLOAT)THEN
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
  ELSE
    CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
  ENDIF
!* ENDUTRA > 


!* -- Ocean mixed layer model prognostic output
!******************************************************************

  ELSEIF(NPOS==NPOSOCP) THEN

      IF(NDIMCDF == 2)THEN
        IDIMID3(1) = NLONID
        IDIMID3(2) = NLATID
        IDIMID3(3) = NTIMID
        IDIM=3
        CASSOC='time y x'
        ICASS=8
      ELSE
        IDIMID3(1) = NLONID
        IDIMID3(2) = NTIMID
        IDIM=2
        CASSOC='time x'
        ICASS=6
      ENDIF

      !--- SST
      NVARID = NCVDEF (NPOS, 'OceanSST', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'degC', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
      &'sea surface temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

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

      NVARID = NCVDEF (NPOS, 'OceanT', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'degC', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
       &'ocean temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

      NVARID = NCVDEF (NPOS, 'OceanS', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'psu', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
       &'ocean salinity', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

      NVARID = NCVDEF (NPOS, 'OceanU', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'ocean u velocity', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

      NVARID = NCVDEF (NPOS, 'OceanV', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'ocean v velocity', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

  ENDIF 

  CALL NCENDF(NPOS, IERR)

  ENDIF ! IF(LPOS(J))

!* -- return to data mode

ENDDO
      
RETURN
END SUBROUTINE SUPCDF
