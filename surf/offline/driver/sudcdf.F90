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
!                o_lke.nc (lake related fluxes)
!                o_ocd.nc (ocean mixed layer diagnostic variables)
!
!                o_co2.nc (CO2 fluxes)
!                o_bio.nc (biomass)
!		 o_veg.nc (vegetation)
!                o_ext.nc (extra)
!                o_til.nc (tiled output)
!                o_vty.nc (output per vegetation type)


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
!        E. Dutra  :  Add new output file for lakes data (o_lke.nc)  : 2008-07-04
!        E. Dutra    :11-2009  snow 2009
!        S. Boussetta/G.Balsamo May 2010 Add CTESSEL based on:  
!	             Marita Voogt (KNMI) new tiling (13), vegetation types (7)
!                            and climatology (dec 2004)
!                    Sebastien LAFONT (ECMWF) LAI,fract,Z0 are read for all the vegetation type
!                                 Then the value are computed only 
!                                 for the dominant low and dominant high 

#endif

USE YOMLUN1S , ONLY : NPOSEFL  ,NPOSSUS   ,NPOSWAT   ,NULOUT &
                    &,NPOSSUB  ,NPOSEVA   ,NPOSCLD   ,NPOSCLM &
                    &,NPOSLKE  ,NPOSOCD &                       !KPP
                    &,NPOSCO2  ,NPOSVEG  ,NPOSEXT    ,NPOSBIO &
		    &,NPOSTIL  ,NPOSVTY
    
USE YOMDPHY  , ONLY : NCSS, NLAT     ,NLON, NCOM &    !KPP
                     &,NVHILO, NTILES

USE YOMLOG1S , ONLY : LACCUMW  ,LRESET    ,CMODID &
                     &,CVERID   ,NACCUR    ,NDIMCDF &
                    &,LWREFL   ,LWRWAT   ,LWRSUB   ,LWRSUS   ,LWREVA &
                    &,LWRCLD   ,LWRCLM   ,LWRLKE   ,LWROCD &    !KPP
                    &,LWRCO2   ,LWRVEG   ,LWREXT &
	            &,LWRBIO   ,LWRTIL   ,LWRVTY

USE YOMLUN1S , ONLY : RMISS
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
IMPLICIT NONE
#include "netcdf.inc"

!Netcdf Interface
INTEGER IDIMID1(1),IDIMID2(2),IDIMID3(3),IDIMID4(4)
CHARACTER*10 CUNITS
CHARACTER*100 CAVER
CHARACTER*14 CASSOC
CHARACTER*257 CDUM, CDUM2

REAL*4 ZMISS
INTEGER NPOS,IERR,IACCUR,ILUNITS,LNBLNK,ILAVER,NLATID,NLONID,&
     &    NLEVSID,NTIMID,NVARID,NLEVSLID,IDIM,ICASS, &
     &    NVTID,NVTLID,NTILEID,NTILELID
     
!Local variables
INTEGER(KIND=JPIM), PARAMETER ::JPNCDF=15   !KPP JPNCDF=8, 7+1lke+1ocn+6CTESSEL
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
IF(LWRLKE)THEN
  NPOS = NCCRE('o_lke.nc', NCCLOB, IERR)
  NPOSLKE = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_lke.nc OPENED ON UNIT ',NPOSLKE
ENDIF
IF(LWROCD)THEN                                                   !KPP
  NPOS = NCCRE('o_ocd.nc', NCCLOB, IERR)                         !KPP
  NPOSOCD = NPOS                                                 !KPP
  WRITE(NULOUT,*)'NETCDF-FILE o_ocd.nc OPENED ON UNIT ',NPOSOCD  !KPP
ENDIF
IF(LWRCO2)THEN
  NPOS = NCCRE('o_co2.nc', NCCLOB, IERR)
  NPOSCO2 = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_co2.nc OPENED ON UNIT ',NPOSCO2
ENDIF
IF(LWRBIO)THEN
  NPOS = NCCRE('o_bio.nc', NCCLOB, IERR)
  NPOSBIO = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_bio.nc OPENED ON UNIT ',NPOSBIO
ENDIF
IF(LWRVEG)THEN
  NPOS = NCCRE('o_veg.nc', NCCLOB, IERR)
  NPOSVEG = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_veg.nc OPENED ON UNIT ',NPOSVEG
ENDIF
IF(LWREXT)THEN
  NPOS = NCCRE('o_ext.nc', NCCLOB, IERR)
  NPOSEXT = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_ext.nc OPENED ON UNIT ',NPOSEXT
ENDIF
IF(LWRTIL)THEN
  NPOS = NCCRE('o_til.nc', NCCLOB, IERR)
  NPOSTIL = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_til.nc OPENED ON UNIT ',NPOSTIL
ENDIF
IF(LWRVTY)THEN
  NPOS = NCCRE('o_vty.nc', NCCLOB, IERR)
  NPOSVTY = NPOS
  WRITE(NULOUT,*)'NETCDF-FILE o_vty.nc OPENED ON UNIT ',NPOSVTY
ENDIF




!23456789012345678901234567890123456789012345678901234567890123456789012
IPOS(1)=NPOSEFL
IPOS(2)=NPOSWAT
IPOS(3)=NPOSSUS
IPOS(4)=NPOSSUB
IPOS(5)=NPOSEVA
IPOS(6)=NPOSCLD
IPOS(7)=NPOSCLM
IPOS(8)=NPOSLKE
IPOS(9)=NPOSOCD  !KPP
IPOS(10)=NPOSCO2
IPOS(11)=NPOSBIO
IPOS(12)=NPOSVEG
IPOS(13)=NPOSEXT
IPOS(14)=NPOSTIL
IPOS(15)=NPOSVTY



LPOS(1)=LWREFL
LPOS(2)=LWRWAT
LPOS(3)=LWRSUS
LPOS(4)=LWRSUB
LPOS(5)=LWREVA
LPOS(6)=LWRCLD
LPOS(7)=LWRCLM
LPOS(8)=LWRLKE
LPOS(9)=LWROCD   !KPP
LPOS(10)=LWRCO2 !CTESSEL
LPOS(11)=LWRBIO !CTESSEL
LPOS(12)=LWRVEG !CTESSEL
LPOS(13)=LWREXT !CTESSEL
LPOS(14)=LWRTIL !CTESSEL
LPOS(15)=LWRVTY !CTESSEL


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
    ELSEIF(NPOS == NPOSOCD )THEN
      NLEVSID = NCDDEF(NPOS, 'nlevs', NCOM+1, IERR)                !KPP
    ENDIF
    IF (NPOS .NE. NPOSCLM) THEN
      NTIMID = NCDDEF(NPOS, 'time', NCUNLIM, IERR)
    ENDIF

    IF (NPOS == NPOSVEG .OR. NPOS == NPOSVTY) THEN
      NVTID = NCDDEF(NPOS, 'vtype', NVHILO, IERR)
    ENDIF 
    IF (NPOS == NPOSTIL) THEN
      NTILEID = NCDDEF(NPOS, 'tile', NTILES, IERR)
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

!     ocean mixed layer model levels
    IF(NPOS == NPOSOCD)THEN                                        !KPP
      IDIMID1(1) = NLEVSID
      NLEVSLID = NCVDEF (NPOS, 'nlevs', NCDOUBLE,1,IDIMID1, IERR)  !KPP
      CALL NCAPTC (NPOS, NLEVSLID, 'units', NCCHAR, 1,'m', IERR)   !KPP
      CALL NCAPTC (NPOS, NLEVSLID, 'long_name', NCCHAR, 5,&        !KPP
     &            'depth', IERR)                                   !KPP
    ENDIF                                                          !KPP


!     vegetation types
    IF(NPOS == NPOSVEG .OR. NPOS == NPOSVTY)THEN
      IDIMID1(1) = NVTID
      NVTLID = NCVDEF (NPOS, 'vtype', NCLONG,1,IDIMID1, IERR)
      CALL NCAPTC (NPOS, NVTLID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVTLID, 'long_name', NCCHAR, 22,&
     &            'vegetation type number', IERR)
      WRITE(CDUM,'(2A)')'1=deciduous;2=coniferous;3=evergreen;',&
     &                  '4=c3grass;5=c4grass;6=c3crops;7=c4crops'
      CALL NCAPTC (NPOS, NVTLID, 'index', NCCHAR, 76,CDUM, IERR)
    ENDIF 

!     tiles
    IF(NPOS == NPOSTIL)THEN
      IDIMID1(1) = NTILEID
      NTILELID = NCVDEF (NPOS, 'tile', NCLONG,1,IDIMID1, IERR)
      CALL NCAPTC (NPOS, NTILELID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NTILELID, 'long_name', NCCHAR, 11,&
     &            'tile number', IERR)
      WRITE(CDUM2,'(4A)')'1=water;2=sea ice;3=interception;4=low veg;',&
     &                  '5=shaded snow;6=high veg;7=exposed snow;8=baresoil'
      CALL NCAPTC (NPOS, NTILELID, 'index', NCCHAR,95,CDUM2, IERR)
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

!     Upward longwave
      NVARID = NCVDEF (NPOS, 'LWup', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Net longwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

! !     Downward shortwave
!       NVARID = NCVDEF (NPOS, 'SWdown', IACCUR, IDIM, IDIMID3, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
!        &'Downward shortwave radiation', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!       IF(IACCUR == NCFLOAT)THEN
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!       ELSE
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!       ENDIF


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

! !* -- interception 
!       NVARID = NCVDEF (NPOS, 'Intercept', IACCUR, IDIM, IDIMID3, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
!        &'Interception', IERR)
!       IF(IACCUR == NCFLOAT)THEN
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!       ELSE
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!       ENDIF
!       CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
!        &ILAVER,CAVER, IERR)       
! 
!       IF(NDIMCDF == 2)THEN
!         IDIMID4(1) = NLONID
!         IDIMID4(2) = NLATID
!         IDIMID4(3) = NLEVSID
!         IDIMID4(4) = NTIMID
!         IDIM=4
!         ICASS=14
!         CASSOC='time nlevs y x'
!       ELSE
!         IDIMID4(1) = NLONID
!         IDIMID4(2) = NLEVSID
!         IDIMID4(3) = NTIMID
!         IDIM=3
!         ICASS=12
!         CASSOC='time nlevs x'
!       ENDIF
! 
! !*    soil water storage change per soil layer 
!       NVARID = NCVDEF (NPOS, 'DelSoilMoistLayer', IACCUR, IDIM, IDIMID4, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 6,'kg/m^2', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 35,&
!        &'Soil water storage change per layer', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!       IF(IACCUR == NCFLOAT)THEN
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!       ELSE
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!       ENDIF
! 
! !*    Root extraction per soil layer 
!       NVARID = NCVDEF (NPOS, 'RootExtLayer', IACCUR, IDIM, IDIMID4, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
!        &'Root extraction per layer', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!       IF(IACCUR == NCFLOAT)THEN
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!       ELSE
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!       ENDIF
!       
! !*    Ground water flux per soil layer 
!       NVARID = NCVDEF (NPOS, 'GWLayer', IACCUR, IDIM, IDIMID4, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
!       CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
!        &'Ground water flux per layer', IERR)
!       CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!       IF(IACCUR == NCFLOAT)THEN
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!       ELSE
!         CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!       ENDIF      

     
!* -- surface state variables
!******************************************************************

    ELSEIF(NPOS  ==  NPOSSUS)THEN

!* -- 2m Temperature
      NVARID = NCVDEF (NPOS, 'T2m', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'2 mt temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- 2m Relative Humidity
      NVARID = NCVDEF (NPOS, 'RH2m', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'%', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'2 mt rel. humid.', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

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

!* -- Excess condensation
      NVARID = NCVDEF (NPOS, 'Conds', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,&
       &'Excess condensation', IERR)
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

!* -- Aerodynamic conductence
!      NVARID = NCVDEF (NPOS, 'ACond', IACCUR, IDIM,IDIMID3,IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
!       &'Average Aerodynamic Conductance', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!      IF(IACCUR == NCFLOAT)THEN
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!      ELSE
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!      ENDIF
!      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
!       &ILAVER,CAVER, IERR)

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

!* -- SNOW LIQUID WATER CONTENT
      NVARID = NCVDEF (NPOS, 'WSN', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 25,&
      &'Snow liquid water content', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- heat changes due to rainfall freezinf
      NVARID = NCVDEF (NPOS, 'HFLUXRF', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'W/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 65,&
      &'Heat changes in the snowpack due to freezing rainfall intercepted', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
        
!* -- Mass advected by rainfall
      NVARID = NCVDEF (NPOS, 'MFLUXRF', IACCUR, IDIM,IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 7,'kg/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 33,&
      &'Mass advected to snow by rainfall', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF



      !* -- CO2 fluxes
!******************************************************************

    ELSEIF(NPOS  ==  NPOSCO2)THEN

!* -- Ag=GPP
      NVARID = NCVDEF (NPOS, 'Ag', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Gross CO2 assimilation', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
!       &'Gross primary production', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Rd
      NVARID = NCVDEF (NPOS, 'Rd', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'Dark respiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- An=NPP
      NVARID = NCVDEF (NPOS, 'An', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,&
       &'Net CO2 assimilation', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
!       &'Net primary production', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Rsoil_str
      NVARID = NCVDEF (NPOS, 'Rsoil_str', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 44,&
       &'Respiration from soil and structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Reco
      NVARID = NCVDEF (NPOS, 'Reco', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
       &'Ecosystem Respiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- CO2 flux = NEE
      NVARID = NCVDEF (NPOS, 'CO2flux', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
       &'Net CO2 flux', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
!       &'Net ecosystem exchange', IERR)       
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF


      !* -- Biomass
!******************************************************************

    ELSEIF(NPOS  ==  NPOSBIO)THEN

!* -- LAI
      NVARID = NCVDEF (NPOS, 'lai', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m2/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 15,&
       &'Leaf area index', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF   

!* -- Active biomass
      NVARID = NCVDEF (NPOS, 'biomass', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
       &'Active biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Active biomass loss
      NVARID = NCVDEF (NPOS, 'Bloss', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
       &'Active biomass loss', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Active biomass gain
      NVARID = NCVDEF (NPOS, 'Bgain', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 19,&
       &'Active biomass gain', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Above ground structural biomass
      NVARID = NCVDEF (NPOS, 'Biomstr', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Above ground structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!* -- Below ground structural biomass
      NVARID = NCVDEF (NPOS, 'Biomstr2', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Below ground structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

      !* -- Vegetation variables
!******************************************************************

    ELSEIF(NPOS  ==  NPOSVEG)THEN

      IF(NDIMCDF == 2)THEN
        IDIMID4(1) = NLONID
        IDIMID4(2) = NLATID
        IDIMID4(3) = NVTID
        IDIMID4(4) = NTIMID
        IDIM=4
        ICASS=14
        CASSOC='time vtype y x'
      ELSE
        IDIMID4(1) = NLONID
        IDIMID4(2) = NVTID
        IDIMID4(3) = NTIMID
        IDIM=3
        ICASS=12
        CASSOC='time vtype x'
      ENDIF

!* -- Canopy resistance
      NVARID = NCVDEF (NPOS, 'rc', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'s/m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
       &'canopy resistance', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)    
      
!* -- Aerodynamic resistance
      NVARID = NCVDEF (NPOS, 'ra', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'s/m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'aerodynamic resistance', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF      
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)    

 !* -- LE per vegetation type
      NVARID = NCVDEF (NPOS, 'LEvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 69,&
       &'Latent heat flux for vegetation type, not multilpied by tile fraction',&
       &IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)      

 !* -- Stress function F2 per vegetation type
      NVARID = NCVDEF (NPOS, 'f2vt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
       &'stress function F2',IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)      

 !* -- Ds, specific humidity deficit at canopy level per vegetation type
      NVARID = NCVDEF (NPOS, 'dsvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/kg', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 41,&
       &'Specific humidity deficit at canopy level',IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

 !* -- Dmax, max. specific humidity deficit per vegetation type
      NVARID = NCVDEF (NPOS, 'dmaxvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/kg', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 33,&
       &'Maximum specific humidity deficit',IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR) 
        
      !* -- extra variables
!******************************************************************

    ELSEIF (NPOS == NPOSEXT ) THEN 

!* -- Snow fraction
      NVARID = NCVDEF (NPOS, 'snfr', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,&
       &'Snow fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF 
      
!* -- Interception fraction
      NVARID = NCVDEF (NPOS, 'intfr', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
       &'Interception fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF 
      
!* -- Tair (forcing T+1, end of time step)
      NVARID = NCVDEF (NPOS, 'Tair', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Tair (forcing, end of time step)', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF       
 
!* -- Qair (forcing T+1, end of time step)
      NVARID = NCVDEF (NPOS, 'Qair', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/kg', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Qair (forcing, end of time step)', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF       
  
!* -- Uwind (forcing T+1, end of time step)
      NVARID = NCVDEF (NPOS, 'Uwind', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
       &'Uwind (forcing, end of time step)', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF       
  
!* -- Vwind (forcing T+1, end of time step)
      NVARID = NCVDEF (NPOS, 'Vwind', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
       &'Vwind (forcing, end of time step)', IERR)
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

    
    !* -- Lake surface balance 
!******************************************************************

    ELSE IF(NPOS == NPOSLKE)THEN

!     Net shortwave
      NVARID = NCVDEF (NPOS, 'LSWnet', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 28,&
       &'Lake Net shortwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Net longwave
      NVARID = NCVDEF (NPOS, 'LLWnet', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
       &'Lake Net longwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Latent heat flux
      NVARID = NCVDEF (NPOS, 'LQle', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,&
       &'Lake Average latent heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Sensible heat flux
      NVARID = NCVDEF (NPOS, 'LQh', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Lake Average sensible heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!     Upward longwave
      NVARID = NCVDEF (NPOS, 'LLWup', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'W/m^2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 27,&
       &'LAKE Net longwave radiation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      
      !*lake evaporation
      NVARID = NCVDEF (NPOS, 'LEvap', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, ILUNITS,CUNITS, IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 23,&
       &'LAKE evapotranspiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'time_representation', NCCHAR,&
       &ILAVER,CAVER, IERR)

!* -- LAKE Surface radiative temperature
      NVARID = NCVDEF (NPOS, 'LSkinT', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 29,&
       &'LAKE Surface skin temperature', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      
      !* -- LAKE cover - fraction of tile 9 
      NVARID = NCVDEF (NPOS, 'Clake', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'0-1', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 18,&
       &'LAKE tile fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

    ELSEIF(NPOS  ==  NPOSOCD)THEN   !KPP
!     
!* -- Ocean Depth
      IF(NDIMCDF == 2)THEN
        IDIMID3(1) = NLONID
        IDIMID3(2) = NLATID
        IDIMID3(3) = NTIMID
        IDIM=3
        ICASS=9
        CASSOC='nlevs y x'
      ELSE
        IDIMID3(1) = NLONID
        IDIMID3(2) = NTIMID
        IDIM=2
        ICASS=7
        CASSOC='nlevs x'
      ENDIF

      NVARID = NCVDEF (NPOS, 'OceanD', IACCUR, IDIM, IDIMID3, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 11,&
       &'ocean depth', IERR)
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

      NVARID = NCVDEF (NPOS, 'OceanL', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'m', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
       &'ocean layer level', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF

!      NVARID = NCVDEF (NPOS, 'OceanT', IACCUR, IDIM, IDIMID4, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 17,&
!       &'ocean temperature', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!      IF(IACCUR == NCFLOAT)THEN
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!      ELSE
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!      ENDIF

!      NVARID = NCVDEF (NPOS, 'OceanS', IACCUR, IDIM, IDIMID4, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'psu', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 14,&
!       &'ocean salinity', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!      IF(IACCUR == NCFLOAT)THEN
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!      ELSE
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!      ENDIF

!      NVARID = NCVDEF (NPOS, 'OceanU', IACCUR, IDIM, IDIMID4, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
!       &'ocean u velocity', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!      IF(IACCUR == NCFLOAT)THEN
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!      ELSE
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!      ENDIF

!      NVARID = NCVDEF (NPOS, 'OceanV', IACCUR, IDIM, IDIMID4, IERR)
!      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 3,'m/s', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
!       &'ocean v velocity', IERR)
!      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!      IF(IACCUR == NCFLOAT)THEN
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!      ELSE
!        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!      ENDIF



      !* -- Tiled output
!******************************************************************

    ELSEIF (NPOS == NPOSTIL ) THEN

      IF(NDIMCDF == 2)THEN
        IDIMID4(1) = NLONID
        IDIMID4(2) = NLATID
        IDIMID4(3) = NTILEID
        IDIMID4(4) = NTIMID
        IDIM=4
        ICASS=13
        CASSOC='time tile y x'
      ELSE
        IDIMID4(1) = NLONID
        IDIMID4(2) = NTILEID
        IDIMID4(3) = NTIMID
        IDIM=3
        ICASS=11
        CASSOC='time tile x'
      ENDIF 

!* -- Tile fraction
      NVARID = NCVDEF (NPOS, 'tifr', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 13,&
       &'Tile fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 152,CDUM2, IERR)     

!* -- Tiled latent heat flux
      NVARID = NCVDEF (NPOS, 'LEti', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'W/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Tiled latent heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 152,CDUM2, IERR)  

!* -- Tiled sensible heat flux
      NVARID = NCVDEF (NPOS, 'Hti', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 4,'W/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Tiled sensible heat flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 152,CDUM2, IERR)  


!!$!* -- Tiled latent heat flux
!!$      NVARID = NCVDEF (NPOS, 'Tskti', IACCUR, IDIM, IDIMID4, IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'K', IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
!!$       &'Tiled skin temperature', IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!!$      IF(IACCUR == NCFLOAT)THEN
!!$        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!!$      ELSE
!!$        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!!$      ENDIF
!!$      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 152,CDUM2, IERR)   
!!$      
!!$!* -- Tiled albedo
!!$      NVARID = NCVDEF (NPOS, 'albti', IACCUR, IDIM, IDIMID4, IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
!!$       &'Tiled albedo', IERR)
!!$      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
!!$      IF(IACCUR == NCFLOAT)THEN
!!$        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
!!$      ELSE
!!$        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
!!$      ENDIF
!!$      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 152,CDUM2, IERR)         


      !* -- Output per vegetation type
!******************************************************************
      
    ELSEIF (NPOS == NPOSVTY ) THEN
    
      IF(NDIMCDF == 2)THEN
        IDIMID4(1) = NLONID
        IDIMID4(2) = NLATID
        IDIMID4(3) = NVTID
        IDIMID4(4) = NTIMID
        IDIM=4
        ICASS=14
        CASSOC='time vtype y x'
      ELSE
        IDIMID4(1) = NLONID
        IDIMID4(2) = NVTID
        IDIMID4(3) = NTIMID
        IDIM=3
        ICASS=12
        CASSOC='time vtype x'
      ENDIF

!* -- Vegetation type fraction
      NVARID = NCVDEF (NPOS, 'vtfr', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 1,'-', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 24,&
       &'Vegetation type fraction', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)      

!* -- LAI per vegetation type
      NVARID = NCVDEF (NPOS, 'laivt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'m2/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 15,&
       &'Leaf area index', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)      

!* -- Active biomass per vegetation type
      NVARID = NCVDEF (NPOS, 'biomassvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 7,&
       &'Biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)    

!* -- Biomass loss per vegetation type
      NVARID = NCVDEF (NPOS, 'Blossvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
       &'Biomass loss', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)    

!* -- Biomass gain per vegetation type
      NVARID = NCVDEF (NPOS, 'Bgainvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
       &'Biomass gain', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- Above ground structural biomass per vegetation type
      NVARID = NCVDEF (NPOS, 'Biomstrvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Above ground structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- Below ground structural biomass per vegetation type
      NVARID = NCVDEF (NPOS, 'Biomstr2vt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 5,'kg/m2', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 31,&
       &'Below ground structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- Ag (GPP) per vegetation type
      NVARID = NCVDEF (NPOS, 'Agvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 22,&
       &'Gross CO2 assimilation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   
      
!* -- Rd per vegetation type
      NVARID = NCVDEF (NPOS, 'Rdvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 16,&
       &'Dark respiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   
      
!* -- An (NPP) per vegetation type
      NVARID = NCVDEF (NPOS, 'Anvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 20,&
       &'Net CO2 assimilation', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- Rsoil_str per vegetation type
      NVARID = NCVDEF (NPOS, 'Rsoil_strvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 44,&
       &'Respiration from soil and structural biomass', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- Reco per vegetation type
      NVARID = NCVDEF (NPOS, 'Recovt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 21,&
       &'Ecosystem Respiration', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)   

!* -- CO2 flux (NEE) per vegetation type
      NVARID = NCVDEF (NPOS, 'CO2fluxvt', IACCUR, IDIM, IDIMID4, IERR)
      CALL NCAPTC (NPOS, NVARID, 'units', NCCHAR, 11,'kg CO2/m2/s', IERR)
      CALL NCAPTC (NPOS, NVARID, 'long_name', NCCHAR, 12,&
       &'Net CO2 flux', IERR)
      CALL NCAPTC (NPOS, NVARID, 'associate', NCCHAR, ICASS,CASSOC, IERR)
      IF(IACCUR == NCFLOAT)THEN
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,ZMISS, IERR)
      ELSE
        CALL NCAPT (NPOS, NVARID, 'missing_value',IACCUR,1,RMISS, IERR)
      ENDIF
      CALL NCAPTC (NPOS, NVARID, 'index', NCCHAR, 76,CDUM, IERR)



    ENDIF
!* -- return to data mode
!******************************************************************
    CALL NCENDF(NPOS, IERR)
  ENDIF
ENDDO

RETURN
END SUBROUTINE SUDCDF
