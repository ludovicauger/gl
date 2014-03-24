SUBROUTINE SUCDFRES_OCEAN_ML

#ifdef DOC

!**** *SUCDFFL * - Routine to initialize NetCDF output

!     Purpose.
!     --------
!           Initialize NetCDF outputfile restartout.nc (restart output file)

!**   Interface.
!     ----------
!        *CALL* *SUCDFRES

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
!        Original     : 2000-7-17
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMLUN1S , ONLY : NPOSRESO  ,NULOUT   ,RMISS
USE YOMDPHY  , ONLY : NCOM, NLAT     ,NLON
USE YOMLOG1S , ONLY : CMODID   ,CVERID   ,NDIMCDF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS

IMPLICIT NONE

#include "netcdf.inc"

INTEGER IDIMID1(1),IDIMID2(2),IDIMID3(3),IDIMID4(4),ISTART1(1),ICOUNT1(1)
INTEGER,ALLOCATABLE:: IVAL2(:)
INTEGER,ALLOCATABLE:: IVAL3(:)
INTEGER NPOS,NLATID,NLONID,NLATI,NLONI,NLEVSI,NCACCUR,&
   & IERR,NLEVSID,NTILID,NMONID,NTIMID,NVARID,IDIM,NTILLID,NMONLID
INTEGER(KIND=JPIM) :: JTILE,JMON

!* -- open NetCDF file

NPOSRESO = NCCRE('restartout_ocn.nc', NCCLOB, IERR)
WRITE(NULOUT,*)'NETCDF-FILE restartout_ocn.nc OPENED ON UNIT ',NPOSRESO
NPOS=NPOSRESO

!* -- create dimensions

NLATI=NLAT
NLONI=NLON
NLEVSI=NCOM+1
IF(NDIMCDF == 2)THEN
  NLATID = NCDDEF(NPOS, 'y', NLATI, IERR)
  NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
ELSE
  NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
  NLATID = NLONID
ENDIF
NLEVSID = NCDDEF(NPOS, 'nlevs', NLEVSI, IERR)
NMONID = NCDDEF(NPOS, 'month', 12, IERR)
NTIMID = NCDDEF(NPOS, 'time', 1, IERR)

!* -- create variables

NCACCUR = NCDOUBLE

!     latitude
IDIMID1(1) = NLATID
NVARID = NCVDEF (NPOS, 'lat', NCACCUR, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 13,'degrees_north', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 8,'latitude', IERR)

!     longitude
IDIMID1(1) = NLONID
NVARID = NCVDEF (NPOS, 'lon', NCACCUR, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 12,'degrees_east', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 9,'longitude', IERR)

!     ocean mixed layer levels
IDIMID1(1) = NLEVSID
NVARID = NCVDEF (NPOS, 'nlevs', NCACCUR, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 5,'depth', IERR)

!     months
IDIMID1(1) = NMONID
NVARID = NCVDEF (NPOS, 'month', NCLONG, 1, IDIMID1, IERR)
NMONLID = NVARID
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 6,'months', IERR)

!     time
IDIMID1(1) = NTIMID
NVARID = NCVDEF (NPOS, 'time', NCACCUR, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 7,'seconds', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
            &'seconds since start', IERR)

!     datum date
!      NVARID = NCVDEF (NPOS, 'date', NCLONG, 1, IDIMID1, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 8,
!     +            'yyyymmdd', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 4,
!     +            'date', IERR)

!     hour
!      NVARID = NCVDEF (NPOS, 'hour', NCLONG, 1, IDIMID1, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,
!     +            'hhmm', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 10,
!     +            'time (UTC)', IERR)

!     step

NVARID = NCVDEF (NPOS, 'step', NCLONG, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'model time step', IERR)

!     model identification
CALL NCAPTC (NPOS, NCGLOBAL, 'modelID', NCCHAR, 20,CMODID, IERR)
!     run version
CALL NCAPTC (NPOS, NCGLOBAL, 'versionID', NCCHAR, 20,CVERID, IERR)
!     model startup
CALL NCAPT (NPOS, NCGLOBAL, 'start_day', NCLONG, 1,NINDAT, IERR)
CALL NCAPT (NPOS, NCGLOBAL, 'start_hour', NCLONG, 1,NSSSSS, IERR)

!* -- Surface characteristics
!***********************************************************************
!     catchment mask
IDIMID2(1) = NLONID
IDIMID2(2) = NLATID
IF(NDIMCDF == 2)THEN
  IDIM=2
ELSE
  IDIM=1
ENDIF
NVARID = NCVDEF (NPOS, 'Mask', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,'Catchment mask', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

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

IF(NDIMCDF == 2)THEN
  IDIMID2(1) = NLONID
  IDIMID2(2) = NLATID
  IDIM=2
ELSE
  IDIMID2(1) = NLONID
  IDIM=1
ENDIF

!     land sea mask
NVARID = NCVDEF (NPOS, 'landsea', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,'land sea mask', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     ocean depth
NVARID = NCVDEF (NPOS, 'OceanD', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 11,'ocean depth', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     soil temperature
IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NLEVSID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLEVSID
  IDIM=2
ENDIF

!     ocean mixed layer level
NVARID = NCVDEF (NPOS, 'OceanL', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,'ocean layer level', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     ocean temperature
NVARID = NCVDEF (NPOS, 'OceanT', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
            &'ocean temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     ocean salinity
NVARID = NCVDEF (NPOS, 'OceanS', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'psu', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
            &'ocean salinity', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     ocean x-velocity
NVARID = NCVDEF (NPOS, 'OceanU', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
            &'ocean u velocity', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     ocean y-velocity
NVARID = NCVDEF (NPOS, 'OceanV', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
            &'ocean v velocity', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)


CALL NCENDF(NPOS, IERR)

!* -- write month data
ISTART1(1)=1
ICOUNT1(1)=12
ALLOCATE (IVAL3(12))
DO JMON=1,12
  IVAL3(JMON)=JMON
ENDDO
CALL NCVPT (NPOS, NMONLID, ISTART1, ICOUNT1, IVAL3, IERR)
DEALLOCATE (IVAL3)
RETURN
END SUBROUTINE SUCDFRES_OCEAN_ML
