SUBROUTINE SUCDFRES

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
!       E. Dutra     2008, add FLAKE restart fields
!       E. Dutra     11/2009 add LAI restart

#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMLUN1S , ONLY : NPOSRES  ,NULOUT   ,RMISS
USE YOMDPHY  , ONLY : NCSS, NLAT     ,NLON      ,NTILES ,NVHILO

USE YOMLOG1S , ONLY : CMODID   ,CVERID   ,NDIMCDF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOEPHY   , ONLY : LEFLAKE  ,LECTESSEL

IMPLICIT NONE

#include "netcdf.inc"

INTEGER IDIMID1(1),IDIMID2(2),IDIMID3(3),IDIMID4(4),ISTART1(1),ICOUNT1(1)
INTEGER,ALLOCATABLE:: IVAL2(:)
INTEGER,ALLOCATABLE:: IVAL3(:)
INTEGER,ALLOCATABLE:: IVAL4(:)
INTEGER NPOS,NLATID,NLONID,NLATI,NLONI,NLEVSI,NTILESI,NCACCUR,&
   & IERR,NLEVSID,NTILID,NMONID,NTIMID,NVARID,IDIM,NTILLID,NMONLID,&
   & NVHILOI,NVHILOBI,NVTID,NVTBID,NVTBLID,NVTLID
INTEGER(KIND=JPIM) :: JTILE,JMON,JVT

!* -- open NetCDF file

NPOSRES = NCCRE('restartout.nc', NCCLOB, IERR)
WRITE(NULOUT,*)'NETCDF-FILE restartout.nc OPENED ON UNIT ',NPOSRES
NPOS=NPOSRES

!* -- create dimensions

NLATI=NLAT
NLONI=NLON
NLEVSI=NCSS
NTILESI=NTILES

NVHILOI=NVHILO ! for Assimilation per vegtype
NVHILOBI=NVHILO+1 ! + Bare soil (for climatology)

IF(NDIMCDF == 2)THEN
  NLATID = NCDDEF(NPOS, 'y', NLATI, IERR)
  NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
ELSE
  NLONID = NCDDEF(NPOS, 'x', NLONI, IERR)
  NLATID = NLONID
ENDIF
NLEVSID = NCDDEF(NPOS, 'nlevs', NLEVSI, IERR)
NTILID = NCDDEF(NPOS, 'ntiles', NTILESI, IERR)
NVTID = NCDDEF(NPOS, 'nvtiles', NVHILOI, IERR)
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

!     soil levels
IDIMID1(1) = NLEVSID
NVARID = NCVDEF (NPOS, 'nlevs', NCACCUR, 1, IDIMID1, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,'soil level centre', IERR)

!     tiles
IDIMID1(1) = NTILID
NVARID = NCVDEF (NPOS, 'ntiles', NCLONG, 1, IDIMID1, IERR)
NTILLID = NVARID
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,'surface tiles', IERR)

!     vegetation types
IDIMID1(1) = NVTID
NVARID = NCVDEF (NPOS, 'nvtiles', NCLONG, 1, IDIMID1, IERR)
NVTLID = NVARID
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'vegetation tiles', IERR)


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
!     sign convention
CALL NCAPTC (NPOS, NCGLOBAL, 'SurfSgn_convention', NCCHAR, 12,&
            &'Mathematical', IERR)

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

!     momentum roughness
IF(NDIMCDF == 2)THEN
  IDIMID2(1) = NLONID
  IDIMID2(2) = NLATID
  IDIM=2
ELSE
  IDIMID2(1) = NLONID
  IDIM=1
ENDIF
NVARID = NCVDEF (NPOS, 'z0m', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
            &'momentum roughness', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     heat roughness
NVARID = NCVDEF (NPOS, 'lz0h', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
            &'log roughness length for heat', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     monthly albedo
IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NMONID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NMONID
  IDIM=2
ENDIF
NVARID = NCVDEF (NPOS, 'Malbedo', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
            &'monthly surface albedo', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

NVARID = NCVDEF (NPOS, 'Mlail', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
            &'monthly low veg lai', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

NVARID = NCVDEF (NPOS, 'Mlaih', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,&
            &'monthly high veg lai', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)


!     vegetation type fraction
IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NVTID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NVTID
  IDIM=2
ENDIF


!     reference respiration

NVARID = NCVDEF (NPOS, 'r0vt', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,'reference respiration', IERR)

!     monthly values for each vegetation type
IF(NDIMCDF == 2)THEN
  IDIMID4(1) = NLONID
  IDIMID4(2) = NLATID
  IDIMID4(3) = NVTID
  IDIMID4(4) = NMONID
  IDIM=4
ELSE
  IDIMID4(1) = NLONID
  IDIMID4(2) = NVTID
  IDIMID4(3) = NMONID  
  IDIM=3
ENDIF




!     monthly LAI 
NVARID = NCVDEF (NPOS, 'Mlai', NCACCUR, IDIM, IDIMID4, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
            &'monthly leaf area index', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)


!     single values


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

!     geopotential
NVARID = NCVDEF (NPOS, 'geopot', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'m2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,&
            &'surface geopotential', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     low vegetation coverage
NVARID = NCVDEF (NPOS, 'cvl', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
            &'low vegetation coverage', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     high vegetation coverage
NVARID = NCVDEF (NPOS, 'cvh', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
            &'high vegetation coverage', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     low vegetation type
NVARID = NCVDEF (NPOS, 'tvl', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
            &'low vegetation type', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     high vegetation type
NVARID = NCVDEF (NPOS, 'tvh', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
            &'high vegetation type', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     soil type
NVARID = NCVDEF (NPOS, 'sotype', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 9,'soil type', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     orographic variance
NVARID = NCVDEF (NPOS, 'sdor', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
            &'St. Dev. of Orograp', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     sst
NVARID = NCVDEF (NPOS, 'sst', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
            &'sea surface temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     sea ice fraction
NVARID = NCVDEF (NPOS, 'seaice', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'sea ice fraction', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!* -- Tile specific quantities
!***********************************************************************
!     sensible heat flux
IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NTILID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NTILID
  IDIM=2
ENDIF
NVARID = NCVDEF (NPOS, 'Qh', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'W/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
            &'sensible heat flux per tile', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     latent heat flux
NVARID = NCVDEF (NPOS, 'Evap', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m2s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
            &'moisture flux per tile', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     momentum flux u
NVARID = NCVDEF (NPOS, 'Momu', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/ms2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
            &'momentum flux East-West', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     momentum flux v
NVARID = NCVDEF (NPOS, 'Momv', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/ms2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
            &'momentum flux North-South', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     skin temperature per tile
NVARID = NCVDEF (NPOS, 'Tskin', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
            &'Skin temperature per tile', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)


!* -- Vegetation type specific quantities
!***********************************************************************
IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NVTID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NVTID
  IDIM=2
ENDIF

!     daily net CO2 assimilation
NVARID = NCVDEF (NPOS, 'Anday', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 45,&
            &'Daily sum of net CO2 assimilation per vegtype', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     maximum leaf assimilation
NVARID = NCVDEF (NPOS, 'Anfm', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 37,&
            &'Maximum leaf assimilation per vegtype', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     respiration of above ground structural biomass
NVARID = NCVDEF (NPOS, 'Rstr', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 9,'kg CO2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 59,&
            &'Daily sum of respiration of above ground structural biomass',&
	    & IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     respiration of below ground structural biomass
NVARID = NCVDEF (NPOS, 'Rstr2', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 9,'kg CO2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 59,&
            &'Daily sum of respiration of below ground structural biomass',&
	    & IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     biomass of previous day
NVARID = NCVDEF (NPOS, 'Blast', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 30,&
            &'Active biomass of previous day', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)



!*-- Prognostic quantities
!***********************************************************************
IF(NDIMCDF == 2)THEN
  IDIMID2(1) = NLONID
  IDIMID2(2) = NLATID
  IDIM=2
ELSE
  IDIMID2(1) = NLONID
  IDIM=1
ENDIF
!     skin depth
NVARID = NCVDEF (NPOS, 'CanopInt', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
            &'interception layer depth', IERR)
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
NVARID = NCVDEF (NPOS, 'SoilTemp', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'soil temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     soil water content
NVARID = NCVDEF (NPOS, 'SoilMoist', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
            &'soil moisture content per layer', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     sea ice temperature
NVARID = NCVDEF (NPOS, 'icetemp', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
            &'sea ice temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

IF(NDIMCDF == 2)THEN
  IDIMID2(1) = NLONID
  IDIMID2(2) = NLATID
  IDIM=2
ELSE
  IDIMID2(1) = NLONID
  IDIM=1
ENDIF
!     snow water equivalent
NVARID = NCVDEF (NPOS, 'SWE', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
            &'snow water equivalent', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     snow temperature
NVARID = NCVDEF (NPOS, 'SnowT', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,'snow temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     snow albedo
NVARID = NCVDEF (NPOS, 'SAlbedo', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 11,'snow albedo', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     snow density
NVARID = NCVDEF (NPOS, 'snowdens', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m3', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,'snow density', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     average skin temperature
NVARID = NCVDEF (NPOS, 'AvgSurfT', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
            &'average skin temperature', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)


IF ( LEFLAKE ) THEN
! lake ice temperature
  NVARID = NCVDEF (NPOS, 'TLICE', NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,'lake ice temperature', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

! lake mean water temperature
    NVARID = NCVDEF (NPOS, 'TLMNW', NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,'lake mean water temperature', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

! lake mixed layer temperature
    NVARID = NCVDEF (NPOS, 'TLWML', NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 28,'lake mixed layer temperature', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

! lake bottom temperature 
    NVARID = NCVDEF (NPOS, 'TLBOT', NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,'lake bottom temperature', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
  
! lake temperature shape factor 
    NVARID = NCVDEF (NPOS, 'TLSF',NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,'lake temperature shape factor', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
  
!  lake ice thickness 
    NVARID = NCVDEF (NPOS, 'HLICE', NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,'lake ice thickness', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
 
! lake mixed layer thickness 
    NVARID = NCVDEF (NPOS, 'HLML',NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,'lake mixed layer thickness', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
  
  ! Lake depth
    NVARID = NCVDEF (NPOS, 'LDEPTH',NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,'Lake depth', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
  
  ! Lake cover 
    NVARID = NCVDEF (NPOS, 'CLAKE',NCACCUR, IDIM, IDIMID2, IERR)
  CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'0-1', IERR)
  CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 26,'Lake cover - lake mask', IERR)
  CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)
ENDIF  

IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NVTID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NVTID
  IDIM=2
ENDIF

!IF (LECTESSEL) THEN
!     lai per vegetation type
NVARID = NCVDEF (NPOS, 'laivt', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 3,&
            &'LAI', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     Above ground structural biomass per vegetation type
NVARID = NCVDEF (NPOS, 'Biomstr', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
            &'Above ground structural biomass', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!     Below ground structural biomass per vegetation type
NVARID = NCVDEF (NPOS, 'Biomstr2', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
            &'Below ground structural biomass', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!*-- Quantities for respiration calibration
!***********************************************************************

IF(NDIMCDF == 2)THEN
  IDIMID2(1) = NLONID
  IDIMID2(2) = NLATID
  IDIM=2
ELSE
  IDIMID2(1) = NLONID
  IDIM=1
ENDIF

!     Accumulated Q10 factor for respiration calibration
NVARID = NCVDEF (NPOS, 'Q10_acc', NCACCUR, IDIM, IDIMID2, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 15,&
            &'accumulated Q10', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

IF(NDIMCDF == 2)THEN
  IDIMID3(1) = NLONID
  IDIMID3(2) = NLATID
  IDIMID3(3) = NVTID
  IDIM=3
ELSE
  IDIMID3(1) = NLONID
  IDIMID3(2) = NVTID
  IDIM=2
ENDIF

!     Accumulated net assimilation per vegetation type
NVARID = NCVDEF (NPOS, 'Anvt_acc', NCACCUR, IDIM, IDIMID3, IERR)
CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 9,'kg CO2/m2', IERR)
CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 28,&
            &'accumulated net assimilation', IERR)
CALL NCAPT (NPOS, NVARID, 'missing_value',NCDOUBLE,1,RMISS, IERR)

!ENDIF
!***********************************************************************



!* -- return to data mode

CALL NCENDF(NPOS, IERR)

!* -- write tile data

ISTART1(1)=1
ICOUNT1(1)=NTILES
ALLOCATE (IVAL2(NTILES))
DO JTILE=1,NTILES
  IVAL2(JTILE)=JTILE
ENDDO
CALL NCVPT (NPOS, NTILLID, ISTART1, ICOUNT1, IVAL2, IERR)

!* -- write month data

ISTART1(1)=1
ICOUNT1(1)=12
ALLOCATE (IVAL3(12))
DO JMON=1,12
  IVAL3(JMON)=JMON
ENDDO
CALL NCVPT (NPOS, NMONLID, ISTART1, ICOUNT1, IVAL3, IERR)

!* -- write vegetation type data

ISTART1(1)=1
ICOUNT1(1)=NVHILO
ALLOCATE (IVAL4(NVHILO))
DO JVT=1,NVHILO
  IVAL4(JVT)=JVT
ENDDO
CALL NCVPT (NPOS, NVTLID, ISTART1, ICOUNT1, IVAL4, IERR)

DEALLOCATE (IVAL2)
DEALLOCATE (IVAL3)
DEALLOCATE (IVAL4)
RETURN
END SUBROUTINE SUCDFRES
