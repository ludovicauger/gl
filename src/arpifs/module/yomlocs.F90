MODULE YOMLOCS

! Manage observation location information that is extracted from the observation
! object (from the ODB) and required to create the model-to-obs interpolation
! object (the GOMs).

USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCT0   , ONLY : LALLOPR, LCANARI, LELAM, LRPLANE, LECMWF
USE YOMANCS  , ONLY : RMDI, NMDI
USE YOMCST   , ONLY : RPI
USE YOMCOCTP , ONLY : NSATEM, NGTHRB
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC, NPROC
USE YOMDIMO  , ONLY : NACTIM
! for radar reflectivity
USE YOMECTAB , ONLY : NTSLPT, NOBSPROFS, NTSLTOBP
USE YOMDB
USE SATS_MIX , ONLY : BAYRAD_TABLE

IMPLICIT NONE

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"

SAVE

TYPE TLOCS
  REAL(KIND=JPRB)    :: LAT      ! lat@hdr
  REAL(KIND=JPRB)    :: LON      ! lon@hdr
  INTEGER(KIND=JPIM) :: SEQNO    ! seqno@hdr
  INTEGER(KIND=JPIM) :: OBSTYPE  ! obstype@hdr
  INTEGER(KIND=JPIM) :: CODETYPE ! codetype@hdr
  INTEGER(KIND=JPIM) :: AREATYPE ! areatype@hdr
  INTEGER(KIND=JPIM) :: RETRTYPE ! retrtype@hdr
  INTEGER(KIND=JPIM) :: OBSPROF  ! from MKGLOBSTAB_OB
  INTEGER(KIND=JPIM) :: PROFNUM  ! from MKGLOBSTAB_OB
END TYPE TLOCS

!------------------------------------------------------------------------
! Full set of observation location info in form suitable for input to
! the model-obs interpolation operator (GOMs)
TYPE :: TOBSLOCS

  INTEGER(KIND=JPIM), POINTER:: ISTAPROFS(:), ITSLTPROF(:)
  TYPE(TLOCS), POINTER :: YLOCS(:)
  INTEGER(KIND=JPIM), POINTER :: IOTP(:),INPROFS(:)
  INTEGER(KIND=JPIM) :: NACTIM
  INTEGER(KIND=JPIM) :: NOBPROF
  INTEGER(KIND=JPIM) :: NOBPROFG

END TYPE

CONTAINS

!------------------------------------------------------------------------
SUBROUTINE OBSLOCS_CREATE(THIS,YDGEOMETRY,KACTIM,KOBPROF,KOBPROFG,KOBTOT)

  TYPE(TOBSLOCS), INTENT(INOUT) :: THIS
  TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
  INTEGER(KIND=JPIM), INTENT(IN) :: KACTIM,KOBPROF,KOBPROFG,KOBTOT
  INTEGER(KIND=JPIM) :: IOBPROF_BAYRAD, IOBPROFG_BAYRAD
  INTEGER(KIND=JPIM) :: JOBS,JTSLOT,IRET,INFO(0),IOBSPO,IOBSTYPE,ISENSOR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('OBSLOCS_CREATE',0,ZHOOK_HANDLE)

  ALLOCATE(THIS%ISTAPROFS(KACTIM)) ! by number of timeslots
  ALLOCATE(THIS%ITSLTPROF(KACTIM))

  ! Counting profiles to take into account the NOBSPROF declared only for a given sensor (BAYRAD)
  ! This is needed to not have to declare 2D GOMS FOR ALL SATEM
  IF (ANY(BAYRAD_TABLE(:)%LBAY)) THEN

     ! Create obs part of GLOBs first: MAPOMM ordering is required for the next SQL
     IRET = 0
     CALL GETDB('SUGOMS', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  

     IOBPROF_BAYRAD  = KOBPROF
     IOBPROFG_BAYRAD = KOBPROFG
     DO JTSLOT = 1,KACTIM
    
       IOBSPO = NTSLPT(JTSLOT)
       ISENSOR = NMDI

       DO JOBS = 1,NTSLTOBP(MYPROC,JTSLOT)
      
         IOBSPO = IOBSPO + 1
         IOBSTYPE= ROBSU(IOBSPO,MDBOTP)
         IF (IOBSTYPE==NSATEM) THEN
           ISENSOR = ROBSU(IOBSPO,MDBSSIA)
           IF (BAYRAD_TABLE(ISENSOR)%LBAY) THEN
              IOBPROF_BAYRAD  = IOBPROF_BAYRAD + BAYRAD_TABLE(ISENSOR)%KPROF -1
           ENDIF
         ENDIF

       ENDDO
     ENDDO
  
     IOBPROFG_BAYRAD = (IOBPROF_BAYRAD + 512_JPIM)*NPROC
  
     CALL PUTDB('SUGOMS', 0, IRET, INFO, 0)

     ALLOCATE(THIS%YLOCS(IOBPROF_BAYRAD)) ! by number of observations on this PE
     THIS%NACTIM  =KACTIM   ! number of timeslots
     THIS%NOBPROF =IOBPROF_BAYRAD  ! local PE number of observations
     THIS%NOBPROFG=IOBPROFG_BAYRAD ! global number of observations
  ELSE
     ALLOCATE(THIS%YLOCS(KOBPROF)) ! by number of observations on this PE
     THIS%NACTIM  =KACTIM   ! number of timeslots
     THIS%NOBPROF =KOBPROF  ! local PE number of observations
     THIS%NOBPROFG=KOBPROFG ! global number of observations
  ENDIF




  ! AJGDB also includes ODB access (to be passed by argument eventually)
  CALL MKGLOBSTAB_OB(YDGEOMETRY,THIS%ISTAPROFS,THIS%ITSLTPROF,THIS%YLOCS,KACTIM,KOBTOT)

  ! Create obs part of GLOBs first: MAPOMM ordering is required for the next SQL
  IRET = 0
  CALL GETDB('SUGOMS', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  

  ALLOCATE(THIS%IOTP(IRET),THIS%INPROFS(IRET))
  DO JOBS=1,IRET
    IOBSTYPE= ROBSU(JOBS,MDBOTP)
    THIS%IOTP(JOBS)    = IOBSTYPE
    THIS%INPROFS(JOBS) = NOBSPROFS(THIS%IOTP(JOBS))
 
    IF(IOBSTYPE==NSATEM .AND. ANY(BAYRAD_TABLE(:)%LBAY) ) THEN
       ISENSOR = NMDI
       ISENSOR = ROBSU(JOBS,MDBSSIA)
       IF (ISENSOR/=NMDI) THEN
          IF (BAYRAD_TABLE(ISENSOR)%LBAY) THEN
             THIS%INPROFS(JOBS) = BAYRAD_TABLE(ISENSOR)%KPROF
          ENDIF
       ENDIF
    ENDIF
  ENDDO

  CALL PUTDB('SUGOMS', 0, IRET, INFO, 0)

  IF (LHOOK) CALL DR_HOOK('OBSLOCS_CREATE',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE OBSLOCS_CREATE

SUBROUTINE MKGLOBSTAB_OB(YDGEOMETRY,KSTAPROFS, KTSLTPROF, YDL, KACTIM, KOBTOT)
!****-------------------------------------------------------------------
!**** *MKGLOBSTAB_OB* - create global obs tables needed for message
!****                passing of obs. eq., part 1 observation space
!****-------------------------------------------------------------------
!     Interface.
!     ----------
!        *CALL* *MKGLOBSTAB_OB

!     Method.  Find out which processors need to do the interpolation
!     -------  in gridpoint space to obtain the observation equivalents
!              (GOM arrays) for my observations.
!              Do the same for the adjoint where also
!              the halo area is included. Build send and recieve tables
!              to be used in MPOBSEQ and its adjoint. For the adjoint sort
!              by the unique sequence number for reproducibility.

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*
!      Original   : 96-04-01

!     Modifications.
!     --------------
!     V.Guidard/C.Fischer: 02-09-13 correct rlatobs/rlonobs for LAM/4D
!     S.Saarinen  : 02-06-21 : TOVSCV addr. index taken from ODB's MDB_MAPOMM_AT_INDEX
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     S.Saarinen  : 11-Mar-2004 MLNKH2SAT changed to MLNKH2B
!     M.Hamrud    : 15-Mar-2005 New GOM structures/ almost complete rewrite
!     S. Healy    : 11-May-2005 Changes for 2D operators
!     C.Fischer   : 16-Jun-2005 Bloody Mats ! - forces me to re-introduce Aladin
!     E.Wattrelot : 10-Nov-2006 Changes for baysian inversion of reflectivities
!     R. El Khatib: 31-Aug-2007 Some omp directives disabled if NECSX
!     B. CHAPNIK  : 22-Sep-2008 Removal of LSCREEN condition (for traj in aladin 4Dvar)
!     E. Sevault  : 13-Jan-2009 Dynamic reallocation of some temporary obs count arrays
!     K. Yessad (Jan 2010): remove useless variables.
!     M. Lindskog : 4-Jan-2011 Bugfix to prevent crash if obs in center of domain in case of LAM.
!     P. Marguinaud & R. El Khatib : 23-May-2011 Bugfix for Aladin/Arome
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!     M.Hamrud (Apr 2011) : Split out setup of TOVS ctl var to SETUP_TOVSCV
!     G. Mozdzynski (May 2012): further cleaning
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     K. Yessad (July 2014): Move some variables.
!     T. Wilhelmsson (Aug 2015) Split from MKGLOBSTAB with YDL as output to MKGLOBSTAB_MODEL
!     N. Bormann (Feb 2016) Modifications for slant-path radiative transfer
!     F. Duruisseau : 26-sep-2018 BAYRAD, multi-point for specific sensors only, YDL allocated here after NOBPROF recounting
!     R. El Khatib : 31-Jan-2019 fix for single precision compilation
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(INOUT) :: KSTAPROFS(:) ! To MKGLOBSTAB_MODEL
INTEGER(KIND=JPIM), INTENT(INOUT) :: KTSLTPROF(:) ! To MKGLOBSTAB_MODEL
TYPE(TLOCS),        INTENT(INOUT) :: YDL(:)       ! To MKGLOBSTAB_MODEL
INTEGER(KIND=JPIM), INTENT(IN)    :: KACTIM       ! number of timeslots
INTEGER(KIND=JPIM), INTENT(IN)    :: KOBTOT       ! total number of observations

LOGICAL :: LLP
INTEGER(KIND=JPIM) :: IU, IOFFG, IOBSPO, IOBS, IBTOT, ILEN, IOBSTYPE, ICDTYPE, IAD
INTEGER(KIND=JPIM) :: JTSLOT, JOBS, JCOUNT, JROF
REAL(KIND=JPRB)    :: ZLAT, ZLON
INTEGER(KIND=JPIM) :: IRETKODE, INFO(1)
INTEGER(KIND=JPIM) :: ILIMB_ERROR, IRADAR_ERROR
REAL(KIND=JPRB)    :: ZEXT, Z2PI,ZELAT1, ZELAT2, ZELON1, ZELON2, ZX, ZX1, ZX2, ZY, ZY1, ZY2, ZTLON
REAL(KIND=JPRB)    :: ZLON1, ZLAT1, ZLON0, ZLAT0, ZLONC, ZLATC, Z180SPI, ZAZIMUTH
LOGICAL            :: LLCENTRED, LLBAY_RADIF
INTEGER(KIND=JPIM), ALLOCATABLE :: IOBSPROF(:), IPROFNUM(:)
REAL(KIND=JPRB),    ALLOCATABLE :: ZLATOBS(:), ZLONOBS(:)
REAL(KIND=JPRB),    ALLOCATABLE :: ZLAT_2D(:), ZLON_2D(:), ZGELAM(:), ZGELAT(:), ZGNORX(:), ZGNORY(:)
REAL(KIND=JPRB),    ALLOCATABLE :: ZTLAT_2D(:), ZTLON_2D(:), Z_PGX(:), Z_PGY(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IOBNUMA(:)
INTEGER(KIND=JPIM) :: INOBPROF, IACTIM
INTEGER(KIND=JPIM) :: INBPROFS, ISENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fcobs.func.h"

#include "abor1.intfb.h"
#include "limb_plane.intfb.h"
#include "radar_profs.intfb.h"
#include "elalo2xy.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MKGLOBSTAB_OB',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDEGEO=>YDGEOMETRY%YREGEO)
ASSOCIATE(NSTTYP=>YDGEM%NSTTYP, &
 & NDLUXG=>YDDIM%NDLUXG,NDGUNG=>YDDIM%NDGUNG,NDGUXG=>YDDIM%NDGUXG, &
 & NDLUNG=>YDDIM%NDLUNG, &
 & ELON1=>YDEGEO%ELON1,ELAT1=>YDEGEO%ELAT1,ELON2=>YDEGEO%ELON2, &
 & ELAT2=>YDEGEO%ELAT2,EDELX=>YDEGEO%EDELX,EDELY=>YDEGEO%EDELY,ELON0=>YDEGEO%ELON0, &
 & ELAT0=>YDEGEO%ELAT0,ELONC=>YDEGEO%ELONC,ELATC=>YDEGEO%ELATC, LMRT=>YDEGEO%LMRT)
!     ------------------------------------------------------------------

INOBPROF = SIZE(YDL)
IACTIM   = SIZE(KSTAPROFS)

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT
WRITE(NULOUT,*) 'IN MKGLOBSTAB_OB'
CALL GSTATS(1877,0)
INFO(1) = 0

CALL GETDB('MKGLOBSTAB', 0, IRETKODE, INFO, 1, -1, -1, -1, -1, -1, -1)  

IF (IRETKODE /= KOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)'Expecting KOBTOT=',KOBTOT,', but got =',IRETKODE
  CALL ABORTDB('MKGLOBSTAB_OBS','INCONSISTENCIES FROM GETDB',IRETKODE)
ENDIF

!     ------------------------------------------------------------------
!*      0.  ALLOCATIONS OF ARRAYS
!           ---------------------

ALLOCATE(IOBSPROF(INOBPROF))
ALLOCATE(IPROFNUM(INOBPROF))
ALLOCATE(ZLATOBS(INOBPROF))
ALLOCATE(ZLONOBS(INOBPROF))

!     ------------------------------------------------------------------
!*       1.    FIND ALL POSITIONS WE NEED TO INTERPOLATE TO FOR
!              COMPARISON WITH MY OBSERVATIONS
!              -------------------------------

IF(LELAM) THEN
  ZLATOBS(:)=RMDI
  ZLONOBS(:)=RMDI
ENDIF

IBTOT = 0
KSTAPROFS(:) = 0
KTSLTPROF(:) = 0
DO JTSLOT = 1,IACTIM
  KSTAPROFS(JTSLOT) = IBTOT
  IOBSPO = NTSLPT(JTSLOT)
  DO JOBS = 1,NTSLTOBP(MYPROC,JTSLOT)
    IOBSPO = IOBSPO + 1
    IF ( LELAM .AND. (ROBSU(IOBSPO,MDBTLA) == RMDI .OR. &
       & ROBSU(IOBSPO,MDBTLO) == RMDI) ) THEN  
      CYCLE
    ENDIF
    IOBSTYPE= ROBSU(IOBSPO,MDBOTP)
    ICDTYPE = ROBSU(IOBSPO,MDB_CODETYPE_AT_HDR)
    
    ! bayrad
    LLBAY_RADIF = .FALSE.
    IF ((.NOT.LECMWF) .AND. IOBSTYPE==NSATEM) THEN
      ISENSOR = NMDI
      ISENSOR = ROBSU(IOBSPO,MDBSSIA)
      IF (ISENSOR/=NMDI) THEN
         LLBAY_RADIF = BAYRAD_TABLE(ISENSOR)%LBAY
      ENDIF
    ENDIF
    IF (LLBAY_RADIF) THEN
      INBPROFS = BAYRAD_TABLE(ISENSOR)%KPROF
    ELSE
      INBPROFS = NOBSPROFS(IOBSTYPE)
    ENDIF
    !--

    IF(INBPROFS > 1) THEN 

! Allocate the arrays of the lat/lon within the 2D plane (sbh)      

      ALLOCATE(ZLAT_2D(INBPROFS))
      ALLOCATE(ZLON_2D(INBPROFS))
      ALLOCATE(ZTLAT_2D(INBPROFS))
      ALLOCATE(ZTLON_2D(INBPROFS))
 
! call the routine that calculates the lat/lons in the vicinity
! of the reflectivity observation (ew)

      IF (IOBSTYPE==13 .OR. (LLBAY_RADIF .AND. LELAM)) THEN ! radar arome or bayrad arome
 
        CALL RADAR_PROFS(REAL(ROBSU(IOBSPO,MDBLAT),JPRB),REAL(ROBSU(IOBSPO,MDBLON),JPRB),&
         & IOBSTYPE,INBPROFS,ZLAT_2D,ZLON_2D,IRADAR_ERROR,LELAM,200000.0_JPRB)

!  transform lat, lon of my vicinity in X,Y coordinates only for the working grid
!         For the limited area model ALADIN

! initial parameter
        Z2PI=2.0_JPRB*RPI
        Z180SPI  = 180._JPRB/RPI
        ZEXT = (15._JPRB*RPI)/180._JPRB
        ZELAT1 = ELAT1 - ZEXT
        ZELAT2 = ELAT2 + ZEXT
        ZELON1 = ELON1 - ZEXT
        ZELON2 = ELON2 + ZEXT

        IF (ZELON1 < 0.0_JPRB) ZELON1 = ZELON1 + Z2PI
        IF (ZELON2 < 0.0_JPRB) ZELON2 = ZELON2 + Z2PI

!  calculation of the limites of the domain C+I in the working grid
        ZX1 = REAL(NDLUNG-1,JPRB)
        ZX2 = REAL(NDLUXG-1,JPRB)
        ZY1 = REAL(NDGUNG-1,JPRB)
        ZY2 = REAL(NDGUXG-1,JPRB)

!  initialisation (X,Y) coordinates to the missing value (RMDI)
!        DO JCOUNT = 1,INBPROFS
!          IAD = JCOUNT
!          ROBHDR(IAD,MDBTLA) = RMDI
!          ROBHDR(IAD,MDBTLO) = RMDI
!        ENDDO

!  transformation from the sphere to the working grid
        IOBS = 0
        ALLOCATE(Z_PGX(INBPROFS))
        ALLOCATE(Z_PGY(INBPROFS))
        ALLOCATE(IOBNUMA(INBPROFS))
        DO JCOUNT = 1,INBPROFS
          IAD  = JCOUNT
          ZLAT = ZLAT_2D(JCOUNT)
          ZLON = ZLON_2D(JCOUNT)
          IF (ZLON < 0.0_JPRB) ZLON = ZLON + Z2PI
          IF (ELON1 < 0.0_JPRB .OR. ELON1 > Z2PI) CALL ABOR1('ELON1')
          IF (ELON2 < 0.0_JPRB .OR. ELON2 > Z2PI) CALL ABOR1('ELON2')
          IF (ZLON < 0.0_JPRB .OR. ZLON > Z2PI) CALL ABOR1('ZLON')
          ZTLON = (ZLON-ZELON1)*(ZLON-ZELON2)*(ZELON2-ZELON1)
          IF (ZLAT >= ZELAT1.AND.ZLAT <= ZELAT2.AND.ZTLON <= 0.0_JPRB) THEN
            IOBS          = IOBS+1
            IOBNUMA(IOBS) = JOBS
            Z_PGY(IOBS)   = ZLAT
            Z_PGX(IOBS)   = ZLON
          ELSE
!            WRITE(NULOUT,*) 'GREPGEOM Obs at position lat = ',ZLAT_2D(JCOUNT),&
!             &' lon = ',ZLON_2D(JCOUNT),' not found in between corners.'
            ZTLAT_2D(JCOUNT)=ROBSU(IOBSPO,MDBLAT) ! initialisation of profiles corners
            ZTLON_2D(JCOUNT)=ROBSU(IOBSPO,MDBLON) ! initialisation of profiles corners
          ENDIF
        ENDDO
        ILEN = IOBS

        IF (LRPLANE) THEN
          ALLOCATE(ZGELAM(ILEN)) ; ALLOCATE(ZGELAT(ILEN))
          ALLOCATE(ZGNORX(ILEN)) ; ALLOCATE(ZGNORY(ILEN))
          ZGELAM(1:ILEN)=Z_PGX(1:ILEN) ; ZGELAT(1:ILEN)=Z_PGY(1:ILEN)
          ZLON0=ELON0*Z180SPI ; ZLAT0=ELAT0*Z180SPI
          ZLON1=ELON1*Z180SPI ; ZLAT1=ELAT1*Z180SPI
          ZLONC=ELONC*Z180SPI ; ZLATC=ELATC*Z180SPI
          
!          WRITE(NULOUT,*) 'Call ELALO2XY by MKGLOBSTAB_OBS for radar vicinity'

          CALL ELALO2XY(ILEN,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLONC,ZLATC,LMRT,&
           & ZGELAM,ZGELAT,Z_PGX,Z_PGY,ZGNORX,ZGNORY)  
          DEALLOCATE(ZGELAM) ; DEALLOCATE(ZGELAT)
          DEALLOCATE(ZGNORX) ; DEALLOCATE(ZGNORY)
        ELSE
          Z_PGX(1:ILEN)=Z_PGX(1:ILEN)-ELON1
          Z_PGY(1:ILEN)=Z_PGY(1:ILEN)-ELAT1
        ENDIF

!  Initial. of the (X,Y) coord. for the obs. inside the C+I domain
        DO JCOUNT = 1,ILEN
          IAD = IOBNUMA(JCOUNT)
          ZY  = Z_PGY(JCOUNT) / EDELY
          ZX  = Z_PGX(JCOUNT) / EDELX

          IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) THEN
            ZTLAT_2D(JCOUNT) = ZY
            ZTLON_2D(JCOUNT) = ZX
          ELSE
!           WRITE(NULOUT,*) 'GREPGEOM Obs at position lat = ',ZLAT_2D(JCOUNT),&
!            & ' lon = ',ZLON_2D(JCOUNT),' not found in C+I in mkglob for radar'
!            ZTLAT_2D(JCOUNT) = ZY1
!            ZTLON_2D(JCOUNT) = ZX1
            IF (LLBAY_RADIF) THEN
              ZTLAT_2D(JCOUNT) = ROBSU(IOBSPO,MDBTLA)
              ZTLON_2D(JCOUNT) = ROBSU(IOBSPO,MDBTLO)
            ELSE
              ZTLAT_2D(JCOUNT) =ROBSU(IOBSPO,MDBTLA)+(JCOUNT-1.0_JPRB)/512._JPRB
              ZTLON_2D(JCOUNT) =ROBSU(IOBSPO,MDBTLO)+(JCOUNT-1.0_JPRB)/512._JPRB
            ENDIF
          ENDIF
        ENDDO
        DEALLOCATE(Z_PGX)
        DEALLOCATE(Z_PGY)
        DEALLOCATE(IOBNUMA)
! end of transform of my lat, lon of my vicinity in X,Y

        DO JROF=1,INBPROFS
!          ZTLAT_2D(JROF)=ROBSU(IOBSPO,MDBTLA)+1.0_JPRB+(JROF-1.0_JPRB)/2._JPRB
!          ZTLON_2D(JROF)=ROBSU(IOBSPO,MDBTLO)+1.0_JPRB+(JROF-1.0_JPRB)/2._JPRB
          ZTLAT_2D(JROF)= ZTLAT_2D(JROF) + 1.0_JPRB
          ZTLON_2D(JROF)= ZTLON_2D(JROF) + 1.0_JPRB
!          ZLAT_2D(JROF)=ROBSU(IOBSPO,MDBTLA)+1.0_JPRB
!          ZLON_2D(JROF)=ROBSU(IOBSPO,MDBTLO)+1.0_JPRB
!          IF (JROF==1 .OR. JROF==INBPROFS) THEN 
!            WRITE(NULOUT,*)"ZLAT_2D dans mkglobstab_obs",ZTLAT_2D(JROF),ROBSU(IOBSPO,MDBTLA)
!          ENDIF
        ENDDO

      ELSEIF ((.NOT. LELAM).AND.LLBAY_RADIF) THEN  ! bayrad in ARPEGE
        CALL RADAR_PROFS(REAL(ROBSU(IOBSPO,MDBTLA),JPRB),REAL(ROBSU(IOBSPO,MDBTLO),JPRB),&
         &IOBSTYPE,INBPROFS,ZLAT_2D,ZLON_2D,IRADAR_ERROR,LELAM,200000.0_JPRB)
        
        IF (ABS(ZLAT_2D(1)*180./3.14159) >75._JPRB) THEN
          ZLAT_2D(:) = ROBSU(IOBSPO,MDBTLA)
          ZLON_2D(:) = ROBSU(IOBSPO,MDBTLO)
        ENDIF

      ELSE
 ! call the routine that calculates the lat/lons in the plane (sbh)
        IF(IOBSTYPE == NSATEM)THEN
          LLCENTRED = .FALSE.
        ELSE
          LLCENTRED = .TRUE.
        ENDIF
        ZAZIMUTH = ROBDDR(MLNKH2B(IOBSPO),MDB_AZIMUTH_AT_SAT)
        IF(ZAZIMUTH /= RMDI)THEN
          IF(ZAZIMUTH < -360.0_JPRB .OR. ZAZIMUTH > 360.0_JPRB)THEN
            ZAZIMUTH = RMDI
          ELSE
            ZAZIMUTH = RPI/180._JPRB * ZAZIMUTH
          ENDIF
        ENDIF
        IF(IOBSTYPE == NSATEM .AND. .NOT. ICDTYPE == NGTHRB) ZAZIMUTH=RMDI
        CALL LIMB_PLANE(REAL(ROBSU(IOBSPO,MDBLAT),JPRB),REAL(ROBSU(IOBSPO,MDBLON),JPRB),&
         & ZAZIMUTH, &
         & INBPROFS,LLCENTRED,ZLAT_2D,ZLON_2D,ILIMB_ERROR)

      ENDIF

      DO JROF=1,INBPROFS
     
        IBTOT = IBTOT+1
        IF (LCANARI .OR. LELAM) THEN
          IF (LELAM)THEN
! adding profiles from radar_profs in radar case or BAYRAD AROME
            IF ((IOBSTYPE==13) .OR.  (LLBAY_RADIF)) THEN
              ZLATOBS(IBTOT) = ZTLAT_2D(JROF)
              ZLONOBS(IBTOT) = ZTLON_2D(JROF)
            ELSE
! else case of LELAM only in the case of 2D_OPERATOR!!
              ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)+1.0_JPRB
              ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)+1.0_JPRB
            ENDIF
          ELSE
            ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)
            ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)
          ENDIF
        ELSEIF(LLBAY_RADIF.AND.(.NOT.LELAM)) THEN ! BAYRAD ARPEGE
          ZLATOBS(IBTOT) = ZLAT_2D(JROF)
          ZLONOBS(IBTOT) = ZLON_2D(JROF)
        ELSE
          IF(NSTTYP > 1) THEN
            ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)
            ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)
          ELSE
! use the lat-lons calculated in limb_plane (sbh)
            IF (ILIMB_ERROR == 0) THEN 
              ZLATOBS(IBTOT) = ZLAT_2D(JROF)
              ZLONOBS(IBTOT) = ZLON_2D(JROF)
            ELSE

! error in limb_plane 
              ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBLAT) 
              ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBLON)            
            ENDIF 
          ENDIF
        ENDIF
        IOBSPROF(IBTOT) = IOBSPO
        IPROFNUM(IBTOT) = JROF

      ENDDO
      
      DEALLOCATE(ZLAT_2D)
      DEALLOCATE(ZLON_2D)
      DEALLOCATE(ZTLAT_2D)
      DEALLOCATE(ZTLON_2D)
      
    ELSE
      IBTOT = IBTOT+1
      IF (LCANARI .OR. LELAM) THEN
        IF (LELAM) THEN
          ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)+1.0_JPRB
          ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)+1.0_JPRB
        ELSE
          ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)
          ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)
        ENDIF
      ELSE
        IF(NSTTYP > 1) THEN
          ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBTLA)
          ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBTLO)
        ELSE
          ZLATOBS(IBTOT) = ROBSU(IOBSPO,MDBLAT)
          ZLONOBS(IBTOT) = ROBSU(IOBSPO,MDBLON)
        ENDIF
      ENDIF
      IOBSPROF(IBTOT) = IOBSPO
      IPROFNUM(IBTOT) = 1
    ENDIF
  ENDDO
  KTSLTPROF(JTSLOT) = IBTOT - KSTAPROFS(JTSLOT)
ENDDO

!     ------------------------------------------------------------------

! Local position of profiles recieved
DO JTSLOT = 1,IACTIM
  IOFFG = KSTAPROFS(JTSLOT)
  DO JOBS = 1,KTSLTPROF(JTSLOT)
    IOBS = IOFFG+JOBS
    IOBSPO = IOBSPROF(IOBS)
    ROBSU(IOBSPO,MDB_MAPOMM_AT_INDEX) = IOBSPO 
  ENDDO
ENDDO

! Fill YDL with location values for use in MKGLOBSTAB_MODEL
DO JTSLOT = 1,IACTIM
  IOFFG = KSTAPROFS(JTSLOT)
  DO JOBS = 1,KTSLTPROF(JTSLOT)
    IOBS = IOFFG+JOBS
    IOBSPO = IOBSPROF(IOBS)
    YDL(IOBS)%LAT      = ZLATOBS(IOBS)
    YDL(IOBS)%LON      = ZLONOBS(IOBS)
    YDL(IOBS)%SEQNO    = ROBSU(IOBSPO,MDBONM)
    YDL(IOBS)%OBSTYPE  = ROBSU(IOBSPO,MDBOTP)
    YDL(IOBS)%CODETYPE = ROBSU(IOBSPO,MDB_CODETYPE_AT_HDR)
    YDL(IOBS)%AREATYPE = ROBSU(IOBSPO,MDB_AREATYPE_AT_HDR)
    YDL(IOBS)%RETRTYPE = ROBSU(IOBSPO,MDB_RETRTYPE_AT_HDR)
    YDL(IOBS)%OBSPROF  = IOBSPROF(IOBS)
    YDL(IOBS)%PROFNUM  = IPROFNUM(IOBS)
  ENDDO
ENDDO

DEALLOCATE(IOBSPROF)
DEALLOCATE(IPROFNUM)
DEALLOCATE(ZLATOBS)
DEALLOCATE(ZLONOBS)

CALL GSTATS(1877,1)

CALL GSTATS(1783,0)
CALL PUTDB('MKGLOBSTAB', 0, IRETKODE, INFO, 0)
CALL GSTATS(1783,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MKGLOBSTAB_OB',1,ZHOOK_HANDLE)
#include "openmp_obs_undef.h"

END SUBROUTINE MKGLOBSTAB_OB

!------------------------------------------------------------------------
SUBROUTINE OBSLOCS_DESTROY(THIS)
  TYPE(TOBSLOCS), INTENT(INOUT) :: THIS
  DEALLOCATE(THIS%ISTAPROFS,THIS%ITSLTPROF,THIS%YLOCS)
  DEALLOCATE(THIS%IOTP,THIS%INPROFS)
END SUBROUTINE OBSLOCS_DESTROY

END MODULE YOMLOCS
