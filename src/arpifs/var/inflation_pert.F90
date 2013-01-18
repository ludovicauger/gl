SUBROUTINE INFLATION_PERT

!**** *INFLATION_PERT*  - 
!                 FROM RDFPINC

!     Purpose.
!     --------
!        Calculate ensemble mean
!        OR add inflated perturbations to ensemble mean

!**   Interface.
!     ----------
!        *CALL* *INFLATION_PERT

!        Explicit arguments :     none
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See Raynaud et al 2012, QJRMS, adapted from rdfpinc
!        Note that GFL perturbations are not inflated : the GFL state
!        of each member (which is read before inflation_pert in an Arpege file)
!        is left unchanged. 
!        For the ensemble mean calculation, the GFL state is provided
!        by member 1 (which is read before inflation_pert in an Arpege file).

!     Externals.
!     ----------
!        SPECRT   - CONVERT TV to T, or T to TV (Distributed Memory).
!        SUGPQLIM - Limit Q to between 0. and QSat (Dist Memory)
!        SUSPQLIM - Limit Q to between 0. and QSat (.NOT.LGPQ) (Dist Memory)

!     Reference.
!     ----------
!        Raynaud et al 2012, QJRMS, adapted from rdfpinc

!     Author.
!     -------
!        Laure Raynaud and Loik Berre  *Meteo-France*

!     Modifications.
!     --------------
!        Original    : 24-Nov-2010 Adapt rdfpinc into inflation_pert
!        L. Berre    : 07-Jun-2011 Cleaning and regionalize inflation
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : LSPRT    ,LELAM   , LINFLP9 , LINFLF1
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA  , &
 & NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPQ      ,SPSP, SPOR
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ
USE YOMGEM   , ONLY : YRVAB    ,NGPTOT
USE YOMMP    , ONLY : NPSP, MYPROC, NBSETLEV, NBSETSP
USE YOMVAR   , ONLY : NUPTRA   ,LWRIBVEC, MBGVEC
USE YOMJG    , ONLY : JB_STRUCT  ! SPJB_VARS_INFO, N_SPJB_VARS, LENSMEAN_CALC,
                                 ! WJBCONF%CINBGSTATES,WJBCONF%N_BGMEMBERS
USE YOMGRB   , ONLY : NGRBQ, NGRBVO, NGRBD, NGRBT, NGRBLNSP
USE YOMGC    , ONLY : YRGSGEOM_NB
USE YOMCST   , ONLY : RPI

!   ---------------------------------------------------------------------------
IMPLICIT NONE

REAL(KIND=JPRB) :: ZFTDAT(NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZSQOLD(:,:), ZZSQOLD(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSTREF(:), ZSQREF(:), ZFQDAT(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZDTREF(:), ZDQREF(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPGP0(:), ZTMIN(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAPA3(:,:,:,:), ZAPA2(:,:,:), ZAPA2R(:,:,:),&
                            & ZAVGPA3(:,:,:), ZAVGPA2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPOR(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:,:,:), ZGP2(:,:,:,:)

INTEGER(KIND=JPIM) ::  ILEVI, JJLEV, JLEV, IOMASTER, JSP, &
 &                     jmember, JFIELD, IPTJB, JPT, IGPBLKS, IG, &
 &                     INLATBAND, JLATBAND, INFIELD
INTEGER(KIND=JPIM) ::  JSTGLO, ICEND, IBL, JL
INTEGER(KIND=JPIM) :: JGFL
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZLATM(:)
REAL(KIND=JPRB) :: ZCONV, ZLAT_TROPN, ZLAT_TROPS, ZLATR_TZONE
REAL(KIND=JPRB), ALLOCATABLE :: ZY_TROPN(:), ZY_TROPS(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZWEIGHT_NOET(:), ZWEIGHT_TROP(:), ZWEIGHT_SOET(:)
INTEGER(KIND=JPIM) ::  JLAT

LOGICAL :: LLCOR, LLSPRT
REAL(KIND=JPRB) :: ZPREF, ZPTEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_MEAN(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_BAND_VOR(:,:),ZINFLAT_VOR(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_BAND_T(:,:),  ZINFLAT_T(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_BAND_Q(:,:),  ZINFLAT_Q(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_BAND_U(:,:),  ZINFLAT_U(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINFLAT_BAND_LNPS(:), ZINFLAT_LNPS(:,:)

CHARACTER (LEN = 25) ::  clfile

INTERFACE
#include "dir_trans.h"
#include "inv_trans.h"
END INTERFACE

#include "esperee.intfb.h"
#include "gpnorm3.intfb.h"
#include "specrt.intfb.h"
#include "speree.intfb.h"
#include "spnorm.intfb.h"
#include "sugpqlim.intfb.h"
#include "suspqlim.intfb.h"
#include "readvec.intfb.h"
#include "wrmlpp.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INFLATION_PERT',0,ZHOOK_HANDLE)
LLCOR=.NOT.YQ%LGP .AND..NOT.LECMWF

WRITE(NULOUT,*)'BEING IN INFLATION_PERT'

ALLOCATE (ZLATM(NGPTOT))
ZCONV= 180._JPRB/RPI ! conversion from radians to degrees
DO JLAT=1,NGPTOT
  ZLATM(JLAT)=YRGSGEOM_NB%GELAT(JLAT)*ZCONV 
!  WRITE(NULOUT,*) 'BEN, latitudes',JLAT,ZLATM(JLAT)
ENDDO

!*    1.    GET INITIAL SPECTRAL Q VALUES FROM CURRENT MEMBER 
!*          (OR FROM MEMBER 1 IF LENSMEAN_CALC)
!*          read in Arpege file before inflation_pert
!*          This prepares adjustments of Q at the end of the routine
!           --------------------------------------------------------

WRITE(NULOUT,*) ' INFLATION_PERT: NORMS OF HIGH-RES FG'
CALL SPNORM(0)
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LGP) THEN
    CALL GPNORM3 (GFL,YGFL%NDIM,JGFL,YGFLC(JGFL)%CNAME)
  ENDIF
ENDDO

IF(LLCOR) THEN

!*    1.1 COMPUTE THE CRITICAL LEVEL TO APPLY Q CORRECTION

  ILEVI=0
  ZPTEST=30000._JPRB
  ZPREF=100000._JPRB

  DO JLEV=0,NFLEVG
    IF((YRVAB%VAH(JLEV)+YRVAB%VBH(JLEV)*ZPREF) <= ZPTEST) THEN
      ILEVI=ILEVI+1
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'INFLATION_PERT: ILEVI = ', ILEVI

!*    1.2 SAVE INITIAL HUMIDITY ARRAY

  ALLOCATE(ZSQOLD(ILEVI+1,NSPEC2))
  DO JLEV=1,ILEVI+1
    ZSQOLD(JLEV,:)=SPQ(JLEV,:)
  ENDDO
ENDIF

!*    1.3 Convert FG-HR TV to T if necessary.

IF (LSPRT) THEN
  CALL SPECRT(1)
ENDIF
LLSPRT=LSPRT
LSPRT=.FALSE.

IF (NUPTRA>0) THEN

!*    2.    READ GRIB FILES OF ENSEMBLE MEMBER(S)
!           -------------------------------------

! Read grib files of ensemble member(s) and fill associated arrays
! For ensemble mean calculation, all members are read ;
! for inflation, only the current member is read (N_BGMEMBERS=1 in this case)

  ALLOCATE(ZAPA3(NFLSUR,NSPEC2,NS3D,JB_STRUCT%WJBCONF%N_BGMEMBERS))
  ALLOCATE(ZAPA2(NSPEC2,NS2D,JB_STRUCT%WJBCONF%N_BGMEMBERS))
  ALLOCATE(ZSPOR(NSPEC2,JB_STRUCT%WJBCONF%N_BGMEMBERS))

  DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

    !   read a background state

    clfile = JB_STRUCT%WJBCONF%CINBGSTATES
    WRITE (clfile(7:10),'(''m'',I3.3)') jmember
    WRITE (NULOUT,*) 'reading member ',jmember,' from file ',clfile
    CALL READVEC(clfile,LDJB=.FALSE.)

    ZAPA3(:,:,:,jmember) = SPA3(:,:,:)
    IF (NPSP == 1) ZAPA2(:,:,jmember) =  SPA2(:,:)

    DO JSP=1,NSPEC2
      ZSPOR(JSP,jmember)=SPOR(JSP)
    ENDDO

  ENDDO !members

!*    3.    CALCULATE ENSEMBLE MEAN
!*          OR READ ENSEMBLE MEAN AND INFLATE ENSEMBLE
!           ------------------------------------------

! Allocate and initialize ensemble mean arrays
    
  ALLOCATE(ZAVGPA3(NFLSUR,NSPEC2,NS3D))
  ALLOCATE(ZAVGPA2(NSPEC2,NS2D))

  ZAVGPA3 = 0.0_JPRB
  ZAVGPA2 = 0.0_JPRB

  IF (JB_STRUCT%CONFIG%LENSMEAN_CALC) THEN

!*    3.1    CALCULATE AND WRITE ENSEMBLE MEAN (IF LENSMEAN_CALC)
!            ----------------------------------------------------

    DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
      ZAVGPA3(:,:,:) = ZAVGPA3(:,:,:) + &
 &      ZAPA3(:,:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
      ZAVGPA2(:,:)   = ZAVGPA2(:,:)   + &
 &        ZAPA2(:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
    ENDDO

    SPA3(:,:,:) = ZAVGPA3(:,:,:)
    IF (NPSP == 1) SPA2(:,:)=ZAVGPA2(:,:)

    DO JSP=1,NSPEC2
      SPOR(JSP)=ZSPOR(JSP,1)
    ENDDO

    ! WRITE ENSEMBLE MEAN

    IF (LWRIBVEC) THEN
      MBGVEC=0
      jmember=0
      WRITE(NULOUT,*)'WRITING ENS MEAN, i.e. MEMBER',jmember
      CALL wrmlpp ('A')
      CALL PPFLUSH
      CALL PPCLOSE
    ENDIF

  ELSE  ! PREPARE AND REALIZE ENSEMBLE INFLATION

!*    3.2    READ AND ADJUST INFLATION FACTORS
!*           (IF .NOT.LENSMEANCALC)
!            ---------------------------------------

    INFIELD=5
    INLATBAND=4
    IGPBLKS=(NGPTOT-1)/NPROMA+1
    ALLOCATE (ZINFLAT_MEAN(INFIELD,INLATBAND))
    ALLOCATE (ZINFLAT_BAND_VOR(NFLEVG,INLATBAND))
    ALLOCATE (ZINFLAT_BAND_T(NFLEVG,INLATBAND))
    ALLOCATE (ZINFLAT_BAND_Q(NFLEVG,INLATBAND))
    ALLOCATE (ZINFLAT_BAND_U(NFLEVG,INLATBAND))
    ALLOCATE (ZINFLAT_VOR(NPROMA,NFLEVG,IGPBLKS))
    ALLOCATE (ZINFLAT_T(NPROMA,NFLEVG,IGPBLKS))
    ALLOCATE (ZINFLAT_Q(NPROMA,NFLEVG,IGPBLKS))
    ALLOCATE (ZINFLAT_U(NPROMA,NFLEVG,IGPBLKS))
    ALLOCATE (ZINFLAT_BAND_LNPS(INLATBAND))
    ALLOCATE (ZINFLAT_LNPS(NPROMA,IGPBLKS))
    ALLOCATE (ZY_TROPN(NGPTOT))
    ALLOCATE (ZY_TROPS(NGPTOT))
    ALLOCATE (ZWEIGHT_NOET(NGPTOT))
    ALLOCATE (ZWEIGHT_TROP(NGPTOT))
    ALLOCATE (ZWEIGHT_SOET(NGPTOT))

    IOMASTER=1
    IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
      CLFILE='inflation_mean'
      OPEN(UNIT=60,FILE=TRIM(CLFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL')
      DO JFIELD=1,INFIELD
        READ(60,*)
        READ(60,*) ZINFLAT_MEAN(JFIELD,1),ZINFLAT_MEAN(JFIELD,2), &
 &                 ZINFLAT_MEAN(JFIELD,3),ZINFLAT_MEAN(JFIELD,4)
      ENDDO
      READ(60,*)
      DO JLEV=1,NFLEVG
        READ(60,*) ZINFLAT_BAND_T(JLEV,1),ZINFLAT_BAND_T(JLEV,2), &
 &                 ZINFLAT_BAND_T(JLEV,3),ZINFLAT_BAND_T(JLEV,4)
      ENDDO
      READ(60,*)
      DO JLEV=1,NFLEVG
        READ(60,*) ZINFLAT_BAND_Q(JLEV,1),ZINFLAT_BAND_Q(JLEV,2), &
 &                 ZINFLAT_BAND_Q(JLEV,3),ZINFLAT_BAND_Q(JLEV,4)
      ENDDO
      READ(60,*)
      DO JLEV=1,NFLEVG
        READ(60,*) ZINFLAT_BAND_U(JLEV,1),ZINFLAT_BAND_U(JLEV,2), &
 &                 ZINFLAT_BAND_U(JLEV,3),ZINFLAT_BAND_U(JLEV,4)
      ENDDO
    ENDIF

    ! ZINFLAT_BAND_LNPS(:) corresponds to ZINFLAT_MEAN(3,:)
    ZINFLAT_BAND_LNPS(:)=ZINFLAT_MEAN(3,:)

    ! Adjust ZINFLAT_MEAN IF LINFLP9, BUT ONLY ONCE
    ! ZINFLAT_MEAN HAS CONVERGED TO A "MODEL ERROR REGIME",
    ! WHICH CORRESPONDS TO THE INTERVAL [1.0:1.3] ROUGHLY

      IF (LINFLP9) THEN
        DO JLATBAND=1,INLATBAND
          IF ((ZINFLAT_BAND_LNPS(JLATBAND)>1._JPRB ).AND. &
 &            (ZINFLAT_BAND_LNPS(JLATBAND)<1.3_JPRB)) THEN
               ZINFLAT_BAND_LNPS(JLATBAND)= &
 &             1._JPRB+3._JPRB*(ZINFLAT_BAND_LNPS(JLATBAND)-1._JPRB)/2._JPRB
          ENDIF
          DO JLEV=1,NFLEVG
            IF ((ZINFLAT_BAND_T(JLEV,JLATBAND)>1._JPRB ).AND. &
 &              (ZINFLAT_BAND_T(JLEV,JLATBAND)<1.3_JPRB)) THEN
                 ZINFLAT_BAND_T(JLEV,JLATBAND)= &
 &             1._JPRB+3._JPRB*(ZINFLAT_BAND_T(JLEV,JLATBAND)-1._JPRB)/2._JPRB
            ENDIF
          ENDDO
          DO JLEV=1,NFLEVG
            IF ((ZINFLAT_BAND_Q(JLEV,JLATBAND)>1._JPRB ).AND. &
 &              (ZINFLAT_BAND_Q(JLEV,JLATBAND)<1.3_JPRB)) THEN
                 ZINFLAT_BAND_Q(JLEV,JLATBAND)= &
 &             1._JPRB+3._JPRB*(ZINFLAT_BAND_Q(JLEV,JLATBAND)-1._JPRB)/2._JPRB
            ENDIF
          ENDDO
          DO JLEV=1,NFLEVG
            IF ((ZINFLAT_BAND_U(JLEV,JLATBAND)>1._JPRB ).AND. &
 &              (ZINFLAT_BAND_U(JLEV,JLATBAND)<1.3_JPRB)) THEN
                 ZINFLAT_BAND_U(JLEV,JLATBAND)= &
 &             1._JPRB+3._JPRB*(ZINFLAT_BAND_U(JLEV,JLATBAND)-1._JPRB)/2._JPRB
            ENDIF
          ENDDO
        ENDDO
      ENDIF

      WRITE(NULOUT,*) "ZINFLAT_BAND_LNPS=",ZINFLAT_BAND_LNPS
      WRITE(NULOUT,*) "ZINFLAT_BAND_T=",ZINFLAT_BAND_T
      WRITE(NULOUT,*) "ZINFLAT_BAND_U=",ZINFLAT_BAND_U
      WRITE(NULOUT,*) "ZINFLAT_BAND_Q=",ZINFLAT_BAND_Q

      WRITE(NULOUT,*) "ZINFLAT_MEAN=",ZINFLAT_MEAN(:,:)

    ! Define tropical band limits, radius (=half-width) of transition zone,
    ! and normalized distances from tropical band limits
      ZLAT_TROPN=25._JPRB
      ZLAT_TROPS=-25._JPRB
      ZLATR_TZONE=5._JPRB
      DO JLAT=1,NGPTOT
        ZY_TROPN(JLAT)=(ZLATM(JLAT)-ZLAT_TROPN )/ZLATR_TZONE
        ZY_TROPS(JLAT)=(ZLAT_TROPS -ZLATM(JLAT))/ZLATR_TZONE
      ENDDO

    ! Define local weights of the 3 latitude bands
      DO JLAT=1,NGPTOT
        IF (ZLATM(JLAT)>=ZLAT_TROPN+ZLATR_TZONE) THEN
          ZWEIGHT_NOET(JLAT)=1.0_JPRB
          ZWEIGHT_SOET(JLAT)=0.0_JPRB
          ZWEIGHT_TROP(JLAT)=0.0_JPRB
        ELSEIF ((ZLATM(JLAT)< ZLAT_TROPN+ZLATR_TZONE) .AND. &
 &              (ZLATM(JLAT)>=ZLAT_TROPN-ZLATR_TZONE)) THEN
          ZWEIGHT_NOET(JLAT)=(SIN(ZY_TROPN(JLAT)*RPI/2.0_JPRB)+1.0_JPRB)/2.0_JPRB
          ZWEIGHT_SOET(JLAT)=0.0_JPRB
          ZWEIGHT_TROP(JLAT)=1.0_JPRB-ZWEIGHT_NOET(JLAT)
        ELSEIF ((ZLATM(JLAT)< ZLAT_TROPN-ZLATR_TZONE) .AND. &
 &              (ZLATM(JLAT)>=ZLAT_TROPS+ZLATR_TZONE)) THEN
          ZWEIGHT_NOET(JLAT)=0.0_JPRB
          ZWEIGHT_SOET(JLAT)=0.0_JPRB
          ZWEIGHT_TROP(JLAT)=1.0_JPRB
        ELSEIF ((ZLATM(JLAT)< ZLAT_TROPS+ZLATR_TZONE) .AND. &
 &              (ZLATM(JLAT)>=ZLAT_TROPS-ZLATR_TZONE)) THEN
          ZWEIGHT_NOET(JLAT)=0.0_JPRB
          ZWEIGHT_SOET(JLAT)=(SIN(ZY_TROPS(JLAT)*RPI/2.0_JPRB)+1.0_JPRB)/2.0_JPRB
          ZWEIGHT_TROP(JLAT)=1.0_JPRB-ZWEIGHT_SOET(JLAT)
        ELSEIF  (ZLATM(JLAT)<ZLAT_TROPS-ZLATR_TZONE) THEN
          ZWEIGHT_NOET(JLAT)=0.0_JPRB
          ZWEIGHT_SOET(JLAT)=1.0_JPRB
          ZWEIGHT_TROP(JLAT)=0.0_JPRB
        ENDIF
      ENDDO

    ! Transfering ZINFLAT_BAND_* into full gdp arrays ZINFLAT_*
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,ICEND
          JLAT=JSTGLO-1+JL
          ZINFLAT_LNPS(JL,IBL)=     ZWEIGHT_NOET(JLAT)*ZINFLAT_BAND_LNPS(2) &
 &                                + ZWEIGHT_TROP(JLAT)*ZINFLAT_BAND_LNPS(3) &
 &                                + ZWEIGHT_SOET(JLAT)*ZINFLAT_BAND_LNPS(4)
          DO JLEV=1,NFLEVG
            ZINFLAT_T(JL,JLEV,IBL)= ZWEIGHT_NOET(JLAT)*ZINFLAT_BAND_T(JLEV,2) &
 &                                + ZWEIGHT_TROP(JLAT)*ZINFLAT_BAND_T(JLEV,3) &
 &                                + ZWEIGHT_SOET(JLAT)*ZINFLAT_BAND_T(JLEV,4)
            ZINFLAT_U(JL,JLEV,IBL)= ZWEIGHT_NOET(JLAT)*ZINFLAT_BAND_U(JLEV,2) &
 &                                + ZWEIGHT_TROP(JLAT)*ZINFLAT_BAND_U(JLEV,3) &
 &                                + ZWEIGHT_SOET(JLAT)*ZINFLAT_BAND_U(JLEV,4)
            ZINFLAT_Q(JL,JLEV,IBL)= ZWEIGHT_NOET(JLAT)*ZINFLAT_BAND_Q(JLEV,2) &
 &                                + ZWEIGHT_TROP(JLAT)*ZINFLAT_BAND_Q(JLEV,3) &
 &                                + ZWEIGHT_SOET(JLAT)*ZINFLAT_BAND_Q(JLEV,4)
          ENDDO
        ENDDO
      ENDDO

    ! Special case for "neutral inflation" (i.e. inflation factor = 1)
      IF (LINFLF1) THEN
        ZINFLAT_LNPS(:,:)=1._JPRB
        ZINFLAT_T(:,:,:)=1._JPRB
        ZINFLAT_U(:,:,:)=1._JPRB
        ZINFLAT_Q(:,:,:)=1._JPRB
      ENDIF

!*    3.3    READ ENSEMBLE MEAN AND INFLATE ENSEMBLE
!*           (IF .NOT.LENSMEANCALC)
!            ---------------------------------------

    ! ALLOCATE SPECIFIC DEPARTURE ARRAYS
    ALLOCATE(ZAPA2R(NS2D,NSPEC2,JB_STRUCT%WJBCONF%N_BGMEMBERS))
    ALLOCATE(ZGP3(NPROMA,NFLSUR,NS3D,IGPBLKS,JB_STRUCT%WJBCONF%N_BGMEMBERS))
    ALLOCATE(ZGP2(NPROMA,NS2D,IGPBLKS,JB_STRUCT%WJBCONF%N_BGMEMBERS))

    ! READ AND STORE THE ENSEMBLE MEAN

    clfile = JB_STRUCT%WJBCONF%CINBGSTATES
    jmember=0
    WRITE (clfile(7:10),'(''m'',I3.3)') jmember
    WRITE (NULOUT,*) 'reading ens. mean, i.e. member ',jmember,' from file ',clfile
    CALL READVEC(clfile,LDJB=.FALSE.)

    ZAVGPA3(:,:,:) = SPA3(:,:,:)
    IF (NPSP == 1) ZAVGPA2(:,:) =  SPA2(:,:)

    DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

      MBGVEC=jmember

      ! COMPUTE DIFFERENCE FROM THE MEAN

      ZAPA3(:,:,:,jmember) = ZAPA3(:,:,:,jmember) - ZAVGPA3(:,:,:)
      IF (NPSP == 1)  ZAPA2(:,:,jmember) = ZAPA2(:,:,jmember) - ZAVGPA2(:,:)

      ! TRANSFORM SPECTRAL PERTURBATIONS TO GDP SPACE

      ALLOCATE (IVSETSC2(NS2D))
      IG=0
      DO JPT=1,NS2D
        IVSETSC2(IG+1) = NBSETSP
        IG=IG+1
      ENDDO
      DO JPT=1,NS2D
        DO JSP=1,NSPEC2
          ZAPA2R(JPT,JSP,jmember)=ZAPA2(JSP,JPT,jmember)
        ENDDO
      ENDDO
      CALL INV_TRANS(PSPSC3A=ZAPA3(:,:,:,jmember),PSPSC2=ZAPA2R(:,:,jmember),&
       & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,PGP3A=ZGP3(:,:,:,:,jmember),&
       & PGP2=ZGP2(:,:,:,jmember))

      ! INFLATE ENSEMBLE PERTURBATIONS IN GDP SPACE

      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBL=(JSTGLO-1)/NPROMA+1
        DO JL=1,ICEND
          DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
            IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
            IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBLNSP) THEN
              ZGP2(JL,IPTJB,IBL,jmember) = ZINFLAT_LNPS(JL,IBL)*ZGP2(JL,IPTJB,IBL,jmember)
            ELSEIF ( (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBVO).OR. &
      &              (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBD )    ) THEN
              DO JLEV=1,NFLEVG
                ZGP3(JL,JLEV,IPTJB,IBL,jmember) = ZINFLAT_U(JL,JLEV,IBL)*ZGP3(JL,JLEV,IPTJB,IBL,jmember)
              ENDDO
            ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBT) THEN
              DO JLEV=1,NFLEVG
                ZGP3(JL,JLEV,IPTJB,IBL,jmember) = ZINFLAT_T(JL,JLEV,IBL)*ZGP3(JL,JLEV,IPTJB,IBL,jmember)
              ENDDO
            ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBQ) THEN
              DO JLEV=1,NFLEVG
                ZGP3(JL,JLEV,IPTJB,IBL,jmember) = ZINFLAT_Q(JL,JLEV,IBL)*ZGP3(JL,JLEV,IPTJB,IBL,jmember)
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      ! TRANSFORM INFLATED PERTURBATIONS TO SPECTRAL SPACE

      CALL DIR_TRANS(PSPSC3A=ZAPA3(:,:,:,jmember),PSPSC2=ZAPA2R(:,:,jmember),&
     &KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,PGP3A=ZGP3(:,:,:,:,jmember),&
     &PGP2=ZGP2(:,:,:,jmember))

      ! TRANSFER ZAPA2R INTO ZAPA2

      DO JPT=1,NS2D
        DO JSP=1,NSPEC2
          ZAPA2(JSP,JPT,jmember)=ZAPA2R(JPT,JSP,jmember)
        ENDDO
      ENDDO

      ! ADD THE INFLATED DIFFERENCE TO THE ENSEMBLE MEAN (IN SPL SPACE)

      DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

        IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBLNSP) THEN
          SPA2(:,IPTJB) = ZAVGPA2(:,IPTJB) + ZAPA2(:,IPTJB,jmember)
        ELSEIF ( (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBVO).OR. &
      &          (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBD ).OR. &
      &          (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBT ).OR. &
      &          (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE == NGRBQ )    ) THEN
          DO JLEV=1,NFLEVG
            SPA3(JLEV,:,IPTJB) = ZAVGPA3(JLEV,:,IPTJB) + ZAPA3(JLEV,:,IPTJB,jmember)
          ENDDO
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

    ENDDO !jmember

    ! DEALLOCATE SPECIFIC DEPARTURE ARRAYS
    DEALLOCATE(ZAPA2R)
    DEALLOCATE(ZGP3)
    DEALLOCATE(ZGP2)
    DEALLOCATE (IVSETSC2)

    DEALLOCATE (ZINFLAT_BAND_VOR)
    DEALLOCATE (ZINFLAT_BAND_T)
    DEALLOCATE (ZINFLAT_BAND_Q)
    DEALLOCATE (ZINFLAT_BAND_U)
    DEALLOCATE (ZINFLAT_VOR)
    DEALLOCATE (ZINFLAT_T)
    DEALLOCATE (ZINFLAT_Q)
    DEALLOCATE (ZINFLAT_U)
    DEALLOCATE (ZINFLAT_BAND_LNPS)
    DEALLOCATE (ZINFLAT_LNPS)

  ENDIF

  DEALLOCATE(ZAPA3)
  DEALLOCATE(ZAPA2)
  DEALLOCATE(ZSPOR)

  DEALLOCATE(ZAVGPA3)
  DEALLOCATE(ZAVGPA2)

  WRITE(NULOUT,*) ' INFLATION_PERT: NORMS OF LOW-RES INC'
  CALL SPNORM(0)
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP.AND.(YGFLC(JGFL)%NREQIN==1)) THEN
      CALL GPNORM3 (GFL,YGFL%NDIM,JGFL,YGFLC(JGFL)%CNAME)
    ENDIF
  ENDDO

ENDIF   ! NUPTRA

!     ------------------------------------------------------------------
!*    4.    Adjust Grid-Point specific humidity if LGPQ
!*          otherwise spectral Q.
!           -------------------------------------------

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
