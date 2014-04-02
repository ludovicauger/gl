SUBROUTINE SUPCDF
USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUPCDF * - Routine to initialize prognostic NetCDF output

!     Purpose.
!     --------
!           Initialize NetCDF outputfile o_gg.nc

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
#endif

USE YOMLUN1S , ONLY : NPOSGG   ,NULOUT   ,RMISS
USE YOMDPHY  , ONLY : NCSS, NLAT     ,NLON
USE YOMLOG1S , ONLY : CMODID   ,CVERID   ,NACCUR   ,NDIMCDF,LWRGG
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


ZMISS=RMISS

!* -- open NetCDF file

IF(LWRGG)THEN
  NPOS = NCCRE('o_gg.nc', NCCLOB, IERR)
  NPOSGG = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_gg.nc OPENED ON UNIT ',NPOSGG

!* -- output accuracy

  IF (NACCUR == 1) THEN
    IACCUR=NCFLOAT
  ELSEIF (NACCUR == 2) THEN
    IACCUR=NCDOUBLE
  ENDIF

!* -- create dimensions

  NLATI=NLAT
  NLONI=NLON
  NLEVSI=NCSS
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

!     soil levels
  IDIMID1(1) = NLEVSID
  NLEVSLID = NCVDEF (NPOS, 'nlevs', NCDOUBLE, 1, IDIMID1, IERR)
  CALL NCAPTC (NPOS, NLEVSLID, 'units', NCCHAR, 1,'m', IERR)
!      CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,
!     +            'soil level centre', IERR)
  CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 17,&
   &'soil level bottom', IERR)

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

!* -- return to data mode

  CALL NCENDF(NPOS, IERR)
ENDIF
      
RETURN
END SUBROUTINE SUPCDF
