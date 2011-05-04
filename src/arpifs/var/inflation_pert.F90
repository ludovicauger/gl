SUBROUTINE INFLATION_PERT(YDSPEC_INCR,YDGRID_INCR)

!**** *INFLATION_PERT*  - 
!                 FROM RDFPINC

!     Purpose.
!     --------
!        Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *INFLATION_PERT

!        Explicit arguments :     none
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See RDTRA documentation

!     Externals.
!     ----------
!        SUINIF   - READ DATA FROM GRIB/ARPEGE FILES
!        CPGRIDF  - COPY GRID-POINT WORK FILES/BUFFERS
!        CHGRIDF  - ADD/SUB GRID-POINT WORK FILES/BUFFERS
!        WRSPBUF  - WRITE SPECTRAL WORK FILES/BUFFERS
!        RDSPBUF  - WRITE SPECTRAL WORK FILES/BUFFERS
!        CMAC     - NORMAL MODE INITIALIZATION
!        SPECRT   - CONVERT TV to T, or T to TV (Distributed Memory).
!        SYMTRANSIN - Nonlinear inverse transform of humidity control
!                     variable (LGPQ.and.LECMWF)
!        SUGPQLIM - Limit Q to between 0. and QSat (Dist Memory)
!        SUSPQLIM - Limit Q to between 0. and QSat (.NOT.LGPQ) (Dist Memory)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original    : 96-02-23
!     Erik Andersson : 96-04-25  Code for grid-point q and LSPRT
!     Lars Isaksen   : 96-05-05  Adapted for Message Passing
!     Erik Andersson : 96-07-08  Fujitsu vectorisation
!     Adrian Simmons : 96-11-25  No humidity increment if dry background
!     J.-N. Thepaut  : 97-03-12  No humidity increment above 300 hPa
!     F. Taillefer   : 98-03-28  Message Passing for MF
!     F.Bouttier/M.Hortal 98-01-23 Shrink LADJORO constructs to ease maintenance
!     E.Holm         : 98-06-28  Included grid-point ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM/DM'.
!     V.Casse        : 99-02     modification suspqlim
!     Adrian Simmons : 99-10-25  Reinstate humidity inc for dry background
!     JN Thepaut     : 00-06     disable suspqlim if canari called after 4dvar
!      D.Salmond     : 15-10-01  FULLIMP mods
!     Y.Tremolet     : 02-05-21  Form increment before adding to FG.
!     E. Holm        : 03-04-14  New humidity analysis removes SUGPQLIM
!                                and replaces it with nonlinear inverse
!                                transform from control variables to
!                                increments in SYMTRANSIN (only q so far).
!     M.Hamrud       : 03-08-01  GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     E. Holm        : 04-01-26  Ozone nonlinear analysis version included
!                                in SYMTRANSIN.
!     G. Desroziers  : 04-02-18 restore possibility to read low res an and
!                               bg separately
!     JJMorcrette 20070226 prognostic aerosols
!     G. Radnoti     : 06-11-28 for model errors: increment as dummy
!     E. Holm        : 07-06-04 Remove zeroing and tapering off of increments
!                               at model top
!     B. Chapnik     : 22-Sep-2008 Introduction of LELAM case
!     L. Berre       : 24-Nov-2010 Adapt rdfpinc into inflation_pert
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : LSPRT    ,LCANARI  ,LELAM   , NINTERPINCR  ,LINFLP9 ,LINFLF1
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NPROMA   ,NGPBLKS   ,&
 & NFLSUR   ,NSPEC2   ,NS3D     ,NS2D  
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPQ      ,SPSP, SPOR
USE YOMPHY   , ONLY : LREASUR  ,LCONDWT
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YO3, YI, YL, YR, YS, JPAERO, NACTAERO
USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT
USE YOMMP    , ONLY : NPSP, MYPROC
USE YOMCMA   , ONLY : NRESUPD  
USE YOMVAR   , ONLY : NUPTRA   ,L3DFGAT, LWRIBVEC, MBGVEC
USE YOMJG    , ONLY : LJB_NONLINEAR_CVHUM, SPJB_VARS_INFO,N_SPJB_VARS, LENSMEAN_CALC
USE YOMGRB   , ONLY : NGRBQ, NGRBVO, NGRBD, NGRBT, NGRBLNSP, NGRBO3, NGRBAERLG, NGRBGHG, NGRBGRG, &
      & NGRBAERMR01, NGRBAERMR02, NGRBAERMR03, NGRBAERMR04, NGRBAERMR05, NGRBAERMR06, &
      & NGRBAERMR07, NGRBAERMR08, NGRBAERMR09, NGRBAERMR10, NGRBAERMR11, NGRBAERMR12, &
      & NGRBAERMR13, NGRBAERMR14
USE YOMGC    , ONLY : GELAT
USE YOMCST   , ONLY : RPI
USE YOMWAVELET, ONLY : CINBGSTATES, N_BGMEMBERS
USE GRIDPOINT_FIELDS_MIX
USE SPECTRAL_FIELDS_MOD

!   ---------------------------------------------------------------------------
IMPLICIT NONE

TYPE(GRIDPOINT_FIELD), OPTIONAL, INTENT(INOUT) :: YDGRID_INCR
TYPE(SPECTRAL_FIELD),  OPTIONAL, INTENT(INOUT) :: YDSPEC_INCR

REAL(KIND=JPRB) :: ZPA3(NFLSUR,NSPEC2,NS3D)
REAL(KIND=JPRB) :: ZPA2(NSPEC2,NS2D)
REAL(KIND=JPRB) :: ZFTDAT(NSPEC2)
REAL(KIND=JPRB) :: ZGFL(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS)
REAL(KIND=JPRB) :: ZAERO(NPROMA,NFLEVG,NACTAERO,NGPBLKS)
REAL(KIND=JPRB) :: ZTAERINC(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB) :: ZTAER(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB) :: ZAEROFR(NPROMA,NFLEVG,NACTAERO,NGPBLKS)
REAL(KIND=JPRB), ALLOCATABLE :: ZSQOLD(:,:), ZZSQOLD(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSTOLD(:,:), ZSPSPOLD(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSTREF(:), ZSQREF(:), ZFQDAT(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZDTREF(:), ZDQREF(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPGP0(:), ZTMIN(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAPA3(:,:,:,:), ZAPA2(:,:,:), ZAGFL(:,:,:,:,:),&
& ZAVGPA3(:,:,:), ZAVGPA2(:,:), ZAVGFL(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPOR(:,:)

INTEGER(KIND=JPIM) ::  ILEVI, JJLEV, JLEV, JSTGLO, ICEND, IOMASTER, IBL, JSP, JAER, JL, JK, &
& jmember, JFIELD, IPTJB
INTEGER(KIND=JPIM) :: JGFL
INTEGER(KIND=JPIM), DIMENSION(JPAERO) :: IGRBAER

REAL(KIND=JPRB), ALLOCATABLE :: ZLATM(:)
REAL(KIND=JPRB) :: ZCONV 
LOGICAL :: LLAER_ZERO_INC
INTEGER(KIND=JPIM) ::  JLAT

LOGICAL :: LLCOR,  LLREASUR, LLSPRT
INTEGER(KIND=JPIM) :: INREQIN(YGFL%NUMFLDS)
REAL(KIND=JPRB) :: ZPREF, ZPTEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZINFLAT_MEAN(1:5),ZINFLAT_TZ(NFLEVG),ZINFLAT_UZ(NFLEVG)

 CHARACTER (LEN = 25) ::  clfile

#include "esperee.intfb.h"
#include "gpnorm3.intfb.h"
#include "specrt.intfb.h"
#include "speree.intfb.h"
#include "spnorm.intfb.h"
#include "sugpqlim.intfb.h"
#include "suspqlim.intfb.h"
#include "model2moderr.intfb.h"
#include "abor1.intfb.h"
#include "readvec.intfb.h"
#include "wrmlpp.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INFLATION_PERT',0,ZHOOK_HANDLE)
LLCOR=.NOT.YQ%LGP .AND..NOT.LECMWF.AND..NOT.(LCANARI.AND.NRESUPD>1)

WRITE(NULOUT,*)'BEING IN INFLATION_PERT'

! BEN
LLAER_ZERO_INC = .FALSE. ! Set to true to zero out increments above 60 degrees

ALLOCATE (ZLATM(NGPTOT))
ZCONV= 180._JPRB/RPI ! conversion from radians to degrees
DO JLAT=1,NGPTOT
  ZLATM(JLAT)=GELAT(JLAT)*ZCONV 
!  WRITE(NULOUT,*) 'BEN, latitudes', ZLATM(JLAT)
ENDDO

! BEN - array of aerosol gribcodes
IGRBAER(:) = (/NGRBAERMR01, NGRBAERMR02, NGRBAERMR03, NGRBAERMR04, &
 & NGRBAERMR05, NGRBAERMR06, NGRBAERMR07, NGRBAERMR08, NGRBAERMR09, &
 & NGRBAERMR10, NGRBAERMR11, NGRBAERMR12, NGRBAERMR13, NGRBAERMR14, NGRBAERLG/)

!*    1.    OLD SPECTRAL ARRAY (FG-HR)
!           --------------------------

WRITE(NULOUT,*) ' INFLATION_PERT: NORMS OF HIGH-RES FG'
CALL SPNORM(0)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    CALL GPNORM3 (GFL,YGFL%NDIM,JGFL,YGFLC(JGFL)%CNAME)
  ENDIF
ENDDO

IF(LLCOR) THEN

!*    COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

  ILEVI=0
  ZPTEST=30000._JPRB
  ZPREF=100000._JPRB

  DO JLEV=0,NFLEVG
    IF((VAH(JLEV)+VBH(JLEV)*ZPREF) <= ZPTEST) THEN
      ILEVI=ILEVI+1
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'INFLATION_PERT: ILEVI = ', ILEVI

!*    SAVE FG-HR OF HUMIDITY

  ALLOCATE(ZSQOLD(ILEVI+1,NSPEC2))
  DO JLEV=1,ILEVI+1
    ZSQOLD(JLEV,:)=SPQ(JLEV,:)
  ENDDO
ENDIF

!*    1.2   Convert FG-HR TV to T if necessary.

IF (LSPRT) THEN
  CALL SPECRT(1)
ENDIF
LLSPRT=LSPRT
LSPRT=.FALSE.

IF (NUPTRA>0) THEN

!*    1.4   Save FG-HR
  ZPA3(:,:,:)=SPA3(:,:,:)
  IF (NPSP == 1) ZPA2(:,:)  =SPA2(:,:)
  

!*    1.5   SAVE GRID-POINT GFL (FG-HR)

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        ZGFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)=&
         & GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL) 
      ENDDO
    ENDIF
  ENDDO

! BEN - Save aerosol mixing ratios and fractions separately
  IF(NACTAERO > 0) THEN
    ZAERO(:,:,:,:) = 0.0_JPRB
    DO JGFL=1,YGFL%NUMFLDS
      DO JAER=1,NACTAERO
        IF(YGFLC(JGFL)%LGP .AND. YGFLC(JGFL)%IGRBCODE == IGRBAER(JAER) ) THEN
          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1
            ZAERO(1:ICEND,1:NFLEVG,JAER,IBL) = ZGFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
    ZTAER(:,:,:) = 0.0_JPRB
    DO JAER=1,NACTAERO
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        ZTAER(1:ICEND,1:NFLEVG,IBL) =  ZTAER(1:ICEND,1:NFLEVG,IBL) &
         &                                   + ZAERO(1:ICEND,1:NFLEVG,JAER,IBL)
      ENDDO
    ENDDO

    ZAEROFR(:,:,:,:) = 0.0_JPRB
    DO JAER=1,NACTAERO
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,ICEND 
          DO JK=1,NFLEVG
            IF(ZTAER(JL,JK,IBL) > 0.0_JPRB ) THEN
              ZAEROFR(JL,JK,JAER,IBL) = ZAERO(JL,JK,JAER,IBL)/ZTAER(JL,JK,IBL)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

!*    2.    READ LOW RES INCREMENT
!           ----------------------

!*    2.0   We're only going to read upper-air fields, LR-INC.
!           Not cloud fields.
! BEN - increments in aerosol mixing ratio are all zero except for total aerosol mixing ratio 

  LLREASUR=LREASUR
  LREASUR=.FALSE.
  IF (.NOT. LCONDWT .OR. .NOT. LCANARI .OR. L3DFGAT) THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP) THEN
        INREQIN(JGFL)=YGFLC(JGFL)%NREQIN
        IF (YGFLC(JGFL)%IGRBCODE == NGRBQ .OR. YGFLC(JGFL)%IGRBCODE == NGRBO3 .OR. &
         & ANY(YGFLC(JGFL)%IGRBCODE == NGRBGHG(:)) .OR. &
         & ANY(YGFLC(JGFL)%IGRBCODE == NGRBGRG(:)) .OR. &
         & YGFLC(JGFL)%IGRBCODE == NGRBAERLG & 
         &   ) THEN
          YGFLC(JGFL)%NREQIN=1
        ELSE
          YGFLC(JGFL)%NREQIN=0
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!*    2.2   READ ARPEGE OR GRIB DATA (INCR. IF LECMWF=.T., AN IF LECMWF=.F.), T not RT.
  IF (PRESENT(YDSPEC_INCR) .AND. .NOT. PRESENT(YDGRID_INCR)) &
  &  CALL ABOR1('INFLATION_PERT:PRESENT(YDSPEC_INCR) .AND. .NOT. PRESENT(YDGRID_INCR)')
  IF (PRESENT(YDGRID_INCR) .AND. .NOT. PRESENT(YDSPEC_INCR)) &
  &  CALL ABOR1('INFLATION_PERT:PRESENT(YDGRID_INCR) .AND. .NOT. PRESENT(YDSPEC_INCR)')

  IF (PRESENT(YDSPEC_INCR)) THEN
    CALL MODEL2MODERR(-1,YDSPEC_INCR,YDGRID_INCR)
!gr: TV-->T for the increments, provided that they are Tv on input
!    this is a bit dirty because nothing guarantees that the minimization
!    was also with LSPRT=T, the clean way would be to do the Tv-->T conversion
!    in wrmoderr and the T-->Tv in rdmoderr, controlled by LSPRT, just like in
!    suinif, etc....
    IF (LLSPRT) CALL SPECRT(1)
  ENDIF

! Read grib files of ensemble members and fill associated arrays

  ALLOCATE(ZAPA3(NFLSUR,NSPEC2,NS3D,N_BGMEMBERS))
  ALLOCATE(ZAPA2(NSPEC2,NS2D,N_BGMEMBERS))
  ALLOCATE(ZAGFL(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS,N_BGMEMBERS))
  ALLOCATE(ZSPOR(NSPEC2,N_BGMEMBERS))

  DO jmember=1,N_BGMEMBERS

    !   read a background state

    clfile = CINBGSTATES
    WRITE (clfile(7:10),'(''m'',I3.3)') jmember
    WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
    CALL READVEC(clfile,LDJB=.FALSE.)

    ZAPA3(:,:,:,jmember) = SPA3(:,:,:)
    IF (NPSP == 1) ZAPA2(:,:,jmember) =  SPA2(:,:)

    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP) THEN
        ZAGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS,jmember)=&
        & GFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)
      ENDIF
    ENDDO

    DO JSP=1,NSPEC2
      ZSPOR(JSP,jmember)=SPOR(JSP)
    ENDDO

  ENDDO !members

! Allocate and initialize ensemble mean arrays
    
  ALLOCATE(ZAVGPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE(ZAVGPA2(NSPEC2,NS2D))
  ALLOCATE(ZAVGFL(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS))

  ZAVGPA3 = 0.0_JPRB
  ZAVGPA2 = 0.0_JPRB
  ZAVGFL  = 0.0_JPRB

  IF (LENSMEAN_CALC) THEN

  ! Calculation of ensemble mean

    DO jmember=1,N_BGMEMBERS

      ZAVGPA3(:,:,:) = ZAVGPA3(:,:,:) + ZAPA3(:,:,:,jmember)/N_BGMEMBERS 
      ZAVGPA2(:,:)   = ZAVGPA2(:,:)   + ZAPA2(:,:,jmember)/N_BGMEMBERS

      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LGP) THEN
          ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS) = &
        & ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS) + &
        &  ZAGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS,jmember)/N_BGMEMBERS
        ENDIF
      ENDDO 

    ENDDO !members

    ! WRITE ENSEMBLE MEAN

    SPA3(:,:,:) = ZAVGPA3(:,:,:)
    IF (NPSP == 1) SPA2(:,:)=ZAVGPA2(:,:)

    DO JSP=1,NSPEC2
      SPOR(JSP)=ZSPOR(JSP,1)
    ENDDO

    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP) THEN
         GFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS) = &
    & ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)
      ENDIF
    ENDDO

    IF (LWRIBVEC) THEN
      MBGVEC=0
      jmember=0
      WRITE(NULOUT,*)'WRITING ENS MEAN, i.e. MEMBER',jmember
      CALL wrmlpp ('A')
      CALL PPFLUSH
      CALL PPCLOSE
    ENDIF

  ELSE

    ! READ THE ENSEMBLE MEAN

    clfile = CINBGSTATES
    jmember=0
    WRITE (clfile(7:10),'(''m'',I3.3)') jmember
    WRITE (NULOUT,*) 'reading ens. mean, i.e. member ',jmember,' from file ',clfile
    CALL READVEC(clfile,LDJB=.FALSE.)

    ZAVGPA3(:,:,:) = SPA3(:,:,:)
    IF (NPSP == 1) ZAVGPA2(:,:) =  SPA2(:,:)

    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP) THEN
        ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)=&
        &  GFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)
      ENDIF
    ENDDO

    ! COMPUTE DIFFERENCE FROM THE MEAN

    DO jmember=1,N_BGMEMBERS

      MBGVEC=jmember

      ZAPA3(:,:,:,jmember) = ZAPA3(:,:,:,jmember) - ZAVGPA3(:,:,:)
      IF (NPSP == 1)  ZAPA2(:,:,jmember) = ZAPA2(:,:,jmember) - ZAVGPA2(:,:)

      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%MP == YQ%MP) THEN
          IF(YGFLC(JGFL)%LGP) THEN
            ZAGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS,jmember)= &
          & ZAGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS,jmember)-&
         & ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)
          ENDIF
        ENDIF
      ENDDO

      ! ADD THE INFLATED DIFFERENCE TO THE ENS. MEAN

      IOMASTER=1
      IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
        CLFILE='inflation_mean'
        OPEN(UNIT=60,FILE=TRIM(CLFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL')
        DO JFIELD=1,5
          READ(60,*)
          READ(60,*) ZINFLAT_MEAN(JFIELD)
        ENDDO
        READ(60,*)
        DO JLEV=1,NFLEVG
          READ(60,*) ZINFLAT_TZ(JLEV)
        ENDDO
        READ(60,*)
        DO JLEV=1,NFLEVG
          READ(60,*) ZINFLAT_UZ(JLEV)
        ENDDO
        CLOSE(60)
      ENDIF
     
      ! Impose bounds to inflation factor
      !ZINFLAT_MEAN(J) = MIN(ZINFLAT_MEAN(J),REDNMC*SQRT(2))
      !ZINFLAT_MEAN(Q)  = MIN(ZINFLAT_MEAN,REDNMC_Q)

      ! Adjust ZINFLAT_MEAN IF LINFLP9, BUT ONLY ONCE
      ! ZINFLAT_MEAN HAS CONVERGED TO A "MODEL ERROR REGIME",
      ! WHICH CORRESPONDS TO THE INTERVAL [1.0:1.3] ROUGHLY

      IF (LINFLP9) THEN
        IF ((ZINFLAT_MEAN(2)>1._JPRB).AND.(ZINFLAT_MEAN(2)<1.3_JPRB)) THEN
            ZINFLAT_MEAN(:)  = 1._JPRB+3._JPRB*(ZINFLAT_MEAN(:) -1._JPRB)/2._JPRB
        ENDIF
        DO JLEV=1,NFLEVG
          IF ((ZINFLAT_TZ(JLEV)>1._JPRB).AND.(ZINFLAT_TZ(JLEV)<1.3_JPRB)) THEN
            ZINFLAT_TZ(JLEV) = 1._JPRB+3._JPRB*(ZINFLAT_TZ(JLEV)-1._JPRB)/2._JPRB
          ENDIF
          IF ((ZINFLAT_UZ(JLEV)>1._JPRB).AND.(ZINFLAT_UZ(JLEV)<1.3_JPRB)) THEN
            ZINFLAT_UZ(JLEV) = 1._JPRB+3._JPRB*(ZINFLAT_UZ(JLEV)-1._JPRB)/2._JPRB
          ENDIF
        ENDDO
      ENDIF

      ! Special case for "neutral inflation" (i.e. inflation factor = 1)
      IF (LINFLF1) THEN
        ZINFLAT_MEAN(:)=1._JPRB
        ZINFLAT_TZ(:)=1._JPRB
        ZINFLAT_UZ(:)=1._JPRB
      ENDIF

      WRITE(NULOUT,*) "ZINFLAT_MEAN=",ZINFLAT_MEAN(:)
      WRITE(NULOUT,*) "ZINFLAT_TZ=",ZINFLAT_TZ(:)
      WRITE(NULOUT,*) "ZINFLAT_UZ=",ZINFLAT_UZ(:)

      DO JFIELD=1,N_SPJB_VARS
        IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

        IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
          SPA2(:,IPTJB) = ZAVGPA2(:,IPTJB) + ZINFLAT_MEAN(3)*ZAPA2(:,IPTJB,jmember)
        ELSEIF ( (SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBVO).OR. &
      &          (SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBD )    ) THEN
          DO JLEV=1,NFLEVG
            SPA3(JLEV,:,IPTJB) = ZAVGPA3(JLEV,:,IPTJB) + ZINFLAT_UZ(JLEV) * ZAPA3(JLEV,:,IPTJB,jmember)
          ENDDO
        ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBT ) THEN
          DO JLEV=1,NFLEVG
            SPA3(JLEV,:,IPTJB) = ZAVGPA3(JLEV,:,IPTJB) + ZINFLAT_TZ(JLEV) * ZAPA3(JLEV,:,IPTJB,jmember)     
          ENDDO
        ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBQ) THEN
          DO JLEV=1,NFLEVG
            ! Inflation depends on height for humidity
            SPA3(JLEV,:,IPTJB) = ZAVGPA3(JLEV,:,IPTJB) &
         & + (1._JPRB+(ZINFLAT_MEAN(4)-1._JPRB)*JLEV/REAL(NFLEVG))*ZAPA3(JLEV,:,IPTJB,jmember)
          ENDDO
        ENDIF
      ENDDO
  
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%MP == YQ%MP) THEN
          IF(YGFLC(JGFL)%LGP) THEN
            GFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)= &
       & ZAVGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS)+   &
             & (1._JPRB+(ZINFLAT_MEAN(4)-1._JPRB)*JLEV/REAL(NFLEVG)) &
       & *ZAGFL(1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,1:NGPBLKS,jmember)
          ENDIF
        ENDIF
      ENDDO

      DO JSP=1,NSPEC2
        SPOR(JSP)=ZSPOR(JSP,jmember) 
      ENDDO
    
      IF (LWRIBVEC) THEN
        WRITE(NULOUT,*)'WRITING MEMBER',jmember
        CALL wrmlpp ('A')
        CALL PPFLUSH
        CALL PPCLOSE
      ENDIF

    ENDDO

  ENDIF

  DEALLOCATE(ZAPA3)
  DEALLOCATE(ZAPA2)
  DEALLOCATE(ZAGFL)
  DEALLOCATE(ZSPOR)

  DEALLOCATE(ZAVGPA3)
  DEALLOCATE(ZAVGPA2)
  DEALLOCATE(ZAVGFL)

  WRITE(NULOUT,*) ' INFLATION_PERT: NORMS OF LOW-RES INC'
  CALL SPNORM(0)
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP.AND.(YGFLC(JGFL)%NREQIN==1)) THEN
      CALL GPNORM3 (GFL,YGFL%NDIM,JGFL,YGFLC(JGFL)%CNAME)
    ENDIF
  ENDDO

!*    3.    ADD LOW RES INCR AND HIGH RES FG
!           --------------------------------

  IF(LECMWF ) THEN

!antje: Zero GEMS ozone (GO3) increments in the top 5 model levels
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP .AND. YGFLC(JGFL)%IGRBCODE == 210203) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO JLEV=1,5
            GFL(1:ICEND,JLEV,YGFLC(JGFL)%MP,IBL)= 0.0_JPRB
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ENDIF


! BEN - save increments in total aerosol mixing ratio to a specific array
  ZTAERINC(:,:,:) = 0.0_JPRB
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP .AND. YGFLC(JGFL)%IGRBCODE == NGRBAERLG) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1

! BEN - If flag LLAER_ZERO_INC is set to true, zero out tot aerosol increments above 60 degrees 
          IF(LLAER_ZERO_INC) THEN
            DO JL=1,ICEND
              JLAT=JSTGLO - 1 + JL
              IF(ABS(ZLATM(JLAT)) > 60.0_JPRB) THEN
               GFL(JL,1:NFLEVG,YGFLC(JGFL)%MP,IBL) = 0.0_JPRB
!   WRITE(NULOUT,*) 'BEN, lat, increment', ZLATM(JLAT), GFL(JL,1:NFLEVG,YGFLC(JGFL)%MP,IBL) 
              ENDIF
            ENDDO
          ENDIF

         ZTAERINC(1:ICEND,1:NFLEVG,IBL)= GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)

      ENDDO
    ENDIF
  ENDDO

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP) THEN
      IF(YGFLC(JGFL)%NREQIN==1) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          !GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)= &
           !& GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)+&
           !& ZGFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)  
! BEN - Zero out negative concentrations
          IF(YGFLC(JGFL)%IGRBCODE == NGRBAERLG) THEN
            DO JK=1,NFLEVG
              DO JL=1,ICEND
                IF(GFL(JL,JK,YGFLC(JGFL)%MP,IBL) < 0.0_JPRB) GFL(JL,JK,YGFLC(JGFL)%MP,IBL) = 0.0_JPRB
              ENDDO
            ENDDO
          ENDIF
! Antje - Remove negative GRG concentrations
          IF(ANY(YGFLC(JGFL)%IGRBCODE == NGRBGRG(:))) THEN
            DO JK=1,NFLEVG
              DO JL=1,ICEND
                IF(GFL(JL,JK,YGFLC(JGFL)%MP,IBL) < 0.0_JPRB) GFL(JL,JK,YGFLC(JGFL)%MP,IBL) = 1.e-14_JPRB
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ELSE
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          !GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)= &
          ! & ZGFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)  
        ENDDO
      ENDIF
    ENDIF
  ENDDO

!BEN - Redistribute increments in total aerosol mixing ratio into increment in aerosol
!      mixing ratio according to ZAEROFR saved earlier
!BEN - do not add increments in hydrophobic organic matter - commented out
  DO JGFL=1,YGFL%NUMFLDS
    DO JAER=1,NACTAERO
      IF(YGFLC(JGFL)%LGP .AND. YGFLC(JGFL)%IGRBCODE == IGRBAER(JAER)) THEN
!        IF(YGFLC(JGFL)%IGRBCODE .NE. 210008 ) THEN 
          DO JSTGLO=1,NGPTOT,NPROMA
           ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
           IBL=(JSTGLO-1)/NPROMA+1
           GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL) =   &
            &                GFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL) +&
            &                ZAEROFR(1:ICEND,1:NFLEVG,JAER,IBL)*ZTAERINC(1:ICEND,1:NFLEVG,IBL)
! BEN - Zero out negative concentrations
           DO JK=1,NFLEVG
             DO JL=1,ICEND
               IF(GFL(JL,JK,YGFLC(JGFL)%MP,IBL) < 0.0_JPRB) GFL(JL,JK,YGFLC(JGFL)%MP,IBL) = 0.0_JPRB
             ENDDO
           ENDDO
        ENDDO
!       ENDIF
      ENDIF
    ENDDO
  ENDDO

!*    3.9   End of LR-INC read. Re-set temporary switches.

  LREASUR=LLREASUR
  IF (.NOT. LCONDWT .OR. .NOT. LCANARI .OR. L3DFGAT) THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP) THEN
        YGFLC(JGFL)%NREQIN=INREQIN(JGFL)
      ENDIF
    ENDDO
  ENDIF

ENDIF   ! NUPTRA

!     ------------------------------------------------------------------
!*    4.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

IF (.NOT. LJB_NONLINEAR_CVHUM) THEN
  IF (YQ%LGP) THEN
    CALL SUGPQLIM
  ELSE

  !*    4.2   OVERWRITE ZSQREF BY THE HUMIDITY INCREMENT AT LEVEL I.
  !*          ZSQREF CONTAINS NOW THE CORRECTION TERM
  !*          ZSTREF CONTAINS THE REFERENCE LEVEL TEMPERATURE

    IF (LLCOR) THEN
      ALLOCATE(ZSTREF(NSPEC2))
      ALLOCATE(ZSQREF(NSPEC2))
  
      ALLOCATE(ZSPGP0(NGPTOT))
      ALLOCATE(ZDTREF(NGPTOT))
      ALLOCATE(ZDQREF(NGPTOT))

      ZSTREF(:)=SPT(ILEVI+1,:)
      ZSQREF(:)=SPQ(ILEVI+1,:)-ZSQOLD(ILEVI+1,:)

    IF (LELAM) THEN
      CALL ESPEREE(1,1,SPSP,ZSPGP0)
      CALL ESPEREE(1,1,ZSTREF,ZDTREF)
      CALL ESPEREE(1,1,ZSQREF,ZDQREF)
    ELSE
      CALL SPEREE(1,1,SPSP,ZSPGP0)
      CALL SPEREE(1,1,ZSTREF,ZDTREF)
      CALL SPEREE(1,1,ZSQREF,ZDQREF)
    ENDIF

      DEALLOCATE(ZSQREF)
      DEALLOCATE(ZSTREF)
      ALLOCATE(ZFQDAT(NSPEC2))
      ALLOCATE(ZZSQOLD(NSPEC2))
      ALLOCATE(ZTMIN(NGPTOT))

  !* ATTENTION la boucle doit etre dans ce sens !!!
      DO JLEV=NFLEVG,1,-1
        ZFTDAT(:)=SPT(JLEV,:)
        ZFQDAT(:)=SPQ(JLEV,:)
        JJLEV = MIN(JLEV, ILEVI+1)
        ZZSQOLD(:)=ZSQOLD(JJLEV,:)

  !*    4.3   Modify spectral q so that RH is between 0 and 1 (+ smoothing above 375).
        
        IF (.NOT. LELAM) THEN
        CALL SUSPQLIM(ZFTDAT,ZFQDAT,ZSPGP0,ZDQREF,&
         & ZDTREF,ZZSQOLD,JLEV,ILEVI,ZTMIN)  
        SPQ(JLEV,:)=ZFQDAT(:)
        ENDIF
      ENDDO

      DEALLOCATE(ZFQDAT)
      DEALLOCATE(ZSPGP0)
      DEALLOCATE(ZDQREF)
      DEALLOCATE(ZDTREF)
      DEALLOCATE(ZZSQOLD)
      DEALLOCATE(ZSQOLD)
      DEALLOCATE(ZTMIN)
    ENDIF
  ENDIF
ENDIF

!*    4.4   Convert to RT from T, if necessary.

LSPRT = LLSPRT
IF (LSPRT) THEN
  CALL SPECRT(0)
ENDIF

!     ------------------------------------------------------------------
!*    7.    Finished
!           --------

WRITE(NULOUT,*) ' INFLATION_PERT: NORMS OF HIGH-RES AN'
CALL SPNORM(0)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    CALL GPNORM3 (GFL,YGFL%NDIM,JGFL,YGFLC(JGFL)%CNAME)
  ENDIF
ENDDO

DEALLOCATE (ZLATM)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INFLATION_PERT',1,ZHOOK_HANDLE)
END SUBROUTINE INFLATION_PERT
