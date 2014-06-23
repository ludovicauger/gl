#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OPTION! -O nochg
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUHDF_EC

!**** *SUHDF_EC*   - Initialize horizontal diffusion for ECMWF

!     Purpose.
!     --------

!         COMPUTES HORIZONTAL DIFFUSION COEFFICIENTS BY USE OF SHAPE FUNCTION
!         ECMWF version.

!**   Interface.
!     ----------
!        *CALL* *SUHDF_EC

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      ECMWF, after SUHDF, 2012

!     Modifications.
!     --------------
!      N. Semane+P. Bechtold  04-10-2012 replace 3600s by RHOUR and add RPLRADI for small planet
!      F. Vana  15-Mar-2013 : Cleaning, simplification and consistent treatment of top with settings bellow
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMCST   , ONLY : RA       ,RHOUR
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVERT  , ONLY : YRVAB
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_T  ,LSLHD_SVD,LSLHD_SPD,&
 & LSLHD_STATIC ,LSLHD
USE YOMDYN   , ONLY : YRDYN
USE YOMSTA   , ONLY : YRSTA
USE YOMMP    , ONLY : YRMP
USE YOM_YGFL , ONLY : YGFL
USE YOMDYNCORE, ONLY : RPLRADI

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZPRESH(0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: Z_PDILEV(YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: IL, ILEV, ISTDV2, JL, JLEV, JLEVG, JN

LOGICAL :: LLGRID, LLMESO, LLSLHD_W  ,LLSLHD_T  ,LLSLHD_Q  ,LLSLHD_O3 ,&
 & LLSLHD_SVD ,LLSLHD_SPD ,LLSLHD

REAL(KIND=JPRB) :: ZDILEV, ZEFOLD, ZEFOLV, ZENSTDF, ZEPS, ZPRES, ZZDIR
REAL(KIND=JPRB) :: ZP1, ZP2, ZMASK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! spectral viscosity
LOGICAL :: LLSPEC_VISCOSITY
REAL(KIND=JPRB) :: ZFAC, ZQN, ZSPDIFF
INTEGER(KIND=JPIM) :: JNLOC, ISHIFT, IGG

!     ------------------------------------------------------------------

! * FUNCTIONS AND FUNCTION ARGUMENTS:
REAL(KIND=JPRB) :: PDISPE
REAL(KIND=JPRB) :: PDISPEE
REAL(KIND=JPRB) :: PDISPEL
REAL(KIND=JPRB) :: PDISPEX
REAL(KIND=JPRB) :: PDISPEX_L91
REAL(KIND=JPRB) :: PDISPEX_L137
INTEGER(KIND=JPIM) :: KL, KMAX, KN
REAL(KIND=JPRB) :: PEXPDH

! * HORIZONTAL DIFFUSION SHAPE FUNCTIONS:
PDISPE(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))-YRDYN%FRANDH)&
 & /(1.0_JPRB-YRDYN%FRANDH) ) )**PEXPDH  
! modified
PDISPEL(KN,KMAX,PEXPDH,KL)=&
! switch on/off linear diffusion, also at model top
 & 1.0_JPRB* &
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **PEXPDH      *(Z_PDILEV(KL)-1.0_JPRB)+&
 & 0.0_JPRB* &
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH*3/2)*(Z_PDILEV(KL)-1.0_JPRB)+&
! switch on/off linear diffusion
 & 1.0_JPRB* &
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH    )
PDISPEE(KN,KMAX,PEXPDH,KL)=&
 & 1.0_JPRB* &
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **PEXPDH      *(Z_PDILEV(KL)-1.0_JPRB)+ 0.0_JPRB*&
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH*3/2)*(Z_PDILEV(KL)-1.0_JPRB)  
PDISPEX(KN,KMAX,PEXPDH,KL)=&
& 5._JPRB* &
& (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))**2&
& *MAX(9._JPRB-KL,0.0_JPRB)  
PDISPEX_L91(KN,KMAX,PEXPDH,KL)=&
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))))) &
 & *MAX(11._JPRB-KL,0.0_JPRB)
PDISPEX_L137(KN,KMAX,PEXPDH,KL)=&
 & (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))))) &
 & *MAX(16._JPRB-KL,0.0_JPRB)

!     ------------------------------------------------------------------

ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, NFLEVG=>YRDIMV%NFLEVG, &
 & NSMAX=>YRDIM%NSMAX, NDLON=>YRDIM%NDLON, &
 & YQ=>YGFL%YQ, YO3_NL=>YGFL%YO3_NL, YO3=>YGFL%YO3, YQ_NL=>YGFL%YQ_NL, &
 & MYLEVS=>YRMP%MYLEVS, &
 & RDSVD=>YRDYN%RDSVD, RDAMPVDS=>YRDYN%RDAMPVDS, RDIDIV=>YRDYN%RDIDIV, &
 & RDAMPDIVS=>YRDYN%RDAMPDIVS, RDITG=>YRDYN%RDITG, HDIRPD=>YRDYN%HDIRPD, &
 & RDIVD=>YRDYN%RDIVD, RDIPD=>YRDYN%RDIPD, FRANDH=>YRDYN%FRANDH, &
 & REXPDHS=>YRDYN%REXPDHS, RDAMPVORS=>YRDYN%RDAMPVORS, RDIVOR=>YRDYN%RDIVOR, &
 & REXPDH=>YRDYN%REXPDH, SDRED=>YRDYN%SDRED, HDIRSP=>YRDYN%HDIRSP, &
 & RDSVOR=>YRDYN%RDSVOR, HDIRVOR=>YRDYN%HDIRVOR, HDIRQ=>YRDYN%HDIRQ, &
 & HDIRT=>YRDYN%HDIRT, RDSDIV=>YRDYN%RDSDIV, HDIRDIV=>YRDYN%HDIRDIV, &
 & HDIRO3=>YRDYN%HDIRO3, TSTEP=>YRDYN%TSTEP, RDISP=>YRDYN%RDISP, &
 & LGPSTRESS=>YRDYN%LGPSTRESS, LHDIFFM=>YRDYN%LHDIFFM, NDIFFACT=>YRDYN%NDIFFACT)
IF (LHOOK) CALL DR_HOOK('SUHDF_EC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

LLSPEC_VISCOSITY=LGPSTRESS.OR.(NFLEVG == 1)

! * 1.1: Initialization of SLHD keys

LLSLHD    = (.NOT.LSLHD_STATIC) .AND. LSLHD
LLSLHD_W  = (.NOT.LSLHD_STATIC) .AND. LSLHD_W
LLSLHD_T  = (.NOT.LSLHD_STATIC) .AND. LSLHD_T
LLSLHD_Q  = (.NOT.LSLHD_STATIC) .AND. YQ_NL%LSLHD
LLSLHD_O3 = (.NOT.LSLHD_STATIC) .AND. YO3_NL%LSLHD
LLSLHD_SVD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SVD
LLSLHD_SPD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SPD

! To ensure the supporting diffusion is initialized everywhere
IF (LLSLHD_W) THEN
  RDSVOR(:,:)=0._JPRB
  RDSDIV(:,:)=0._JPRB
ENDIF
IF (LLSLHD_SVD) THEN
  RDSVD(:,:)=0._JPRB
ENDIF

! * 1.2: Vertical profiles for ECMWF

  IF(NFLEVG == 19) THEN
    ZENSTDF=2._JPRB
    ISTDV2=6
  ELSE
    ZENSTDF=1.3_JPRB
    ISTDV2=MIN(9,NFLEVG)
    !     ZENSTDF=SQRT(2.)
    !     ISTDV2=MIN(10,NFLEVG)
  ENDIF
  LLMESO=0.5_JPRB*YRVAB%VAH(1) <= 10.5_JPRB
  IF(LLMESO) THEN
    ! * Remark: this piece of code is fully consistent with
    !   lvertfe=F, ndlnpr=0, laprxpk=T
    !   where prehyd(l)=0.5*prehyd(lbar-1)+0.5*prehyd(lbar)
    !   and not completely consistent with the other cases
    !   for lvertfe,ndlnpr,laprxpk.
    WRITE(NULOUT,*) ' SUHDF_EC: ',' Z_PDILEV COMPUTED AS FUNCTION OF PRESSURE: '
    ! FOR MODELS WITH TOP ABOVE 0.105hPa PDILEV INCREASES LINEARLY 
    ! IN LOG10(PRESSURE) FROM 1. AT 10hPa TO 16. AT 0.1hPa.
    ZPRESH(0)=YRVAB%VAH(0)+YRVAB%VBH(0)*YRVAB%VP00
    DO JLEV=1,NFLEVG
      ZPRESH(JLEV)=YRVAB%VAH(JLEV)+YRVAB%VBH(JLEV)*YRVAB%VP00
      ZPRES=0.5_JPRB*(ZPRESH(JLEV)+ZPRESH(JLEV-1))
      ZDILEV=1.0_JPRB+7.5_JPRB*(3._JPRB-LOG10(ZPRES))
      Z_PDILEV(JLEV)=MAX(1.0_JPRB,ZDILEV)
    ENDDO
    WRITE(NULOUT,'(A/(5E24.14))') ' Z_PDILEV: ',(Z_PDILEV(JLEV),JLEV=1,NFLEVG)
  ELSE
    DO JLEV=1,NFLEVG
      Z_PDILEV(JLEV)=MIN(16._JPRB,ZENSTDF**MAX(0,ISTDV2-JLEV))
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!*       2.    MAIN HORIZONTAL DIFFUSION.
!              --------------------------

LLGRID=NSMAX > (NDLON+3)/3
WRITE(NULOUT,*) ' SUHDF_EC, LLGRID=',LLGRID,' NSMAX=',NSMAX,' NDLON=',NDLON
IF(ALLOCATED(YRDYN%RDIGFL)) YRDYN%RDIGFL(:,:,:) = 0.0_JPRB

!*       2.1   Computation of RDI[X] at ECMWF:

  ! for the case LGRADSP=T and LLSPEC_VISCOSITY=F outside the sponge
  ! we want to use less horizontal diffusion
  ZZDIR = REAL(NDIFFACT,JPRB)*TSTEP
  ! Model top (sponge layer) use the previous linear diffusion

  IF (NFLEVG > 1) THEN

    DO JN=0,NSMAX

      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        
        IF( Z_PDILEV(ILEV) > 1.0_JPRB ) THEN
          
          IF(HDIRVOR > 1.0_JPRB) THEN
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
          ENDIF
          IF(HDIRDIV > 1.0_JPRB) THEN
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
              ELSE
                IF(REAL(NSMAX,JPRB)/RPLRADI > 200._JPRB) THEN
                  RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
            ENDIF
          ELSE
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRVOR  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRVOR  
              ELSE
                IF(REAL(NSMAX,JPRB)/RPLRADI > 200._JPRB) THEN
                  RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRVOR
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR              
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
            ENDIF
          ENDIF
        ELSE ! outside sponge 
          IF( LHDIFFM .AND. .NOT.  LLSPEC_VISCOSITY ) THEN
            RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/ZZDIR
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/ZZDIR
          ELSE
            RDIDIV(JLEV,JN)=0.0_JPRB
            RDIVOR(JLEV,JN)=0.0_JPRB
          ENDIF
        ENDIF

        ! nonhydrostatic
        IF(LNHDYN) THEN
          RDIPD(JLEV,JN)=0.0_JPRB
          RDIVD(JLEV,JN)=RDIDIV(JLEV,JN)
        ENDIF
          
        ! not used really
        IF (YQ%LSP) THEN
          YRDYN%RDIGFL(JLEV,JN,YQ%MPSP)= 0.0_JPRB
        ENDIF
        IF (YO3%LSP) THEN
          YRDYN%RDIGFL(JLEV,JN,YO3%MPSP)= 0.0_JPRB
        ENDIF
 
      ENDDO

      ! linear diffusion on T        
      DO JLEVG=1,NFLEVG
        IF( Z_PDILEV(JLEVG) > 1.0_JPRB ) THEN
          IF(HDIRT  > 1.0_JPRB) THEN
            RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG)/HDIRT
          ELSE
            RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)/HDIRVOR
          ENDIF
        ELSE ! outside sponge 
          IF( LHDIFFM .AND. .NOT.  LLSPEC_VISCOSITY ) THEN
            RDITG (JLEVG,JN) = PDISPEL(JN,NSMAX,REXPDH,JLEVG)/ZZDIR
          ELSE
            RDITG (JLEVG,JN) = 0.0_JPRB
          ENDIF
        ENDIF
      ENDDO

      ! linear diffusion on ps
      RDISP(JN)=0.0_JPRB

    ENDDO
  ELSE
    ! shallow water init
    RDIDIV(:,:)=0.0_JPRB
    RDIVOR(:,:)=0.0_JPRB
    RDITG (:,:)=0.0_JPRB
  ENDIF
      
  IF( LLSPEC_VISCOSITY ) THEN

    ! spectral viscosity parameters after Gelb and Gleeson, 2001
    ! within limits 2-4 not very sensitive in the troposphere !
    ZEPS = 2.0_JPRB*RA**3/REAL(NSMAX**3,JPRB)
    ! kills all small scales
    !ZEPS = 1._JPRB/REAL(NSMAX*(NSMAX+1),JPRB)

    ! Pasquelli, equivalent to 0 diffusion
    ! ZEPS = 1.0_JPRB/REAL(2*NSMAX,JPRB)

    ! Pasquelli
    IGG = NSMAX/2
    ! IGG = (REAL(NSMAX*(NSMAX+1),JPRB))**0.495
    ISHIFT=0

    DO JN=0,NSMAX
      
      JNLOC = JN + ISHIFT

      IF( JNLOC > IGG ) THEN

        ZQN=EXP(-0.5_JPRB*REAL(JNLOC-NSMAX,JPRB)**2/REAL(JNLOC-IGG,JPRB)**2)
        ! kills all small scales
        ! ZFAC=REAL(JNLOC*(JNLOC+1),JPRB)
        !  ZSPDIFF=((ZEPS*ZFAC)**2)*(ZQN**2)
!        after Gelb and Gleeson, 2001
        ZFAC=REAL(JNLOC*(JNLOC+1),JPRB)/RA**2
        ZSPDIFF=ZEPS*(ZFAC**2)*(ZQN**2)
      ELSE
        ZSPDIFF=0.0_JPRB
      ENDIF

      DO JLEV=1,NFLEVL
        ! note that shallow water equations only have spectral viscosity now
        RDIVOR(JLEV,JN)=RDIVOR(JLEV,JN)+ZSPDIFF
        RDIDIV(JLEV,JN)=RDIDIV(JLEV,JN)+ZSPDIFF
        
        IF( NFLEVG > 1 ) THEN

          ! nonhydrostatic
          IF(LNHDYN) THEN
            RDIPD(JLEV,JN)=0.0_JPRB
            RDIVD(JLEV,JN)=RDIDIV(JLEV,JN)
          ENDIF
          
          ! not used really
          IF (YQ%LSP) THEN
            YRDYN%RDIGFL(JLEV,JN,YQ%MPSP)= 0.0_JPRB
          ENDIF
          IF (YO3%LSP) THEN
            YRDYN%RDIGFL(JLEV,JN,YO3%MPSP)= 0.0_JPRB
          ENDIF
        ENDIF
      ENDDO ! end level loop

      ! linear diffusion on T        
      DO JLEVG=1,NFLEVG
        RDITG (JLEVG,JN)=RDITG (JLEVG,JN) + ZSPDIFF
      ENDDO
      
      ! no diffusion on lnsp
      RDISP(JN)=0.0_JPRB

    ENDDO ! end wave loop

  ENDIF

  ! old default configuration
  IF( .NOT. LHDIFFM .AND. .NOT. LLSPEC_VISCOSITY ) THEN

  WAVE_LOOP_EC : DO JN=0,NSMAX

    !*       2.1.1 3D variables:

    LEVEL_LOOP1_EC : DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)

      ! outside sponge ...
      IF( Z_PDILEV(ILEV) <= 1.0_JPRB ) THEN

        IF (NFLEVG > 1) THEN
          IF(HDIRVOR > 1.0_JPRB) THEN
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
          ELSE
            RDIVOR(JLEV,JN)=0.0_JPRB
          ENDIF
          IF(HDIRDIV > 1.0_JPRB) THEN
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSE
                IF(REAL(NSMAX,JPRB)/RPLRADI > 200._JPRB) THEN
                  RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
            ENDIF
          ELSE
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRVOR  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRVOR  
              ELSE
                IF(REAL(NSMAX,JPRB)/RPLRADI > 200._JPRB) THEN
                  RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRVOR
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR              
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
            ENDIF
          ENDIF
          IF (YQ%LSP) THEN
            IF(HDIRQ > 1.0_JPRB) THEN
              YRDYN%RDIGFL(JLEV,JN,YQ%MPSP)= &
               & Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRQ
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > 1.0_JPRB) THEN
              YRDYN%RDIGFL(JLEV,JN,YO3%MPSP)= &
               & Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRO3
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF(HDIRPD > 1.0_JPRB) THEN
              RDIPD(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRPD
            ELSE
              RDIPD(JLEV,JN)=0.0_JPRB
            ENDIF
            RDIVD(JLEV,JN)=RDIDIV(JLEV,JN)
          ENDIF
        ELSE
          ! --- Code for shallow-water equations:
          !     SLHD not available
          IF(HDIRVOR > 1.0_JPRB) THEN
            RDIVOR(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRVOR
          ELSE
            RDIVOR(JLEV,JN)=0.0_JPRB
          ENDIF
          IF(HDIRDIV > 1.0_JPRB) THEN
            RDIDIV(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRDIV
          ELSE
            RDIDIV(JLEV,JN)=0.0_JPRB
          ENDIF
          ! --- end of code for shallow-water equations
        ENDIF
      ENDIF
    ENDDO LEVEL_LOOP1_EC
      
    ! outside sponge 

    DO JLEVG=1,NFLEVG
      IF( Z_PDILEV(JLEVG) <= 1.0_JPRB ) THEN
        IF(HDIRT  > 1.0_JPRB) THEN
          RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG)/HDIRT
        ELSE
          RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)/HDIRVOR
        ENDIF
      ENDIF
    ENDDO
    
    !*       2.1.2 2D variables:
    
    IF (HDIRSP > 1.0_JPRB) THEN
      RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
    ELSE
      RDISP(JN)=0.0_JPRB
    ENDIF

  ENDDO WAVE_LOOP_EC

  ENDIF ! .NOT. LHDIFFM



!*       2.2   Make sure the settings is consistent with the sponge layer

! NOTE: Temporary commented out until tested for all available operational configurations

! DO JLEV=NFLEVL-1,1,-1
!   ! Vorticity and divergence
!   DO JN=0,NSMAX
!     RDIDIV(JLEV,JN)=MAX(RDIDIV(JLEV,JN),RDIDIV(JLEV+1,JN))
!     RDIVOR(JLEV,JN)=MAX(RDIVOR(JLEV,JN),RDIVOR(JLEV+1,JN))
!   ENDDO
!   ! Additional NH variables
!   IF(LNHDYN) THEN
!     DO JN=0,NSMAX
!       RDIPD(JLEV,JN)=MAX(RDIPD(JLEV,JN),RDIPD(JLEV+1,JN))
!       RDIVD(JLEV,JN)=MAX(RDIVD(JLEV,JN),RDIVD(JLEV+1,JN))
!     ENDDO
!   ENDIF
!   ! Spectral moisture
!   IF (YQ%LSP) THEN
!     DO JN=0,NSMAX
!       RDIGFL(JLEV,JN,YQ%MPSP)= MAX(RDIGFL(JLEV,JN,YQ%MPSP),RDIGFL(JLEV+1,JN,YQ%MPSP))
!     ENDDO
!   ENDIF
!   ! Spectral ozone
!   IF (YO3%LSP) THEN
!     DO JN=0,NSMAX
!       RDIGFL(JLEV,JN,YO3%MPSP)= MAX(RDIGFL(JLEV,JN,YO3%MPSP),RDIGFL(JLEV+1,JN,YO3%MPSP))
!     ENDDO
!   ENDIF
! ENDDO
! ! Temperature 
! ! (Is not remapped to NFLEVL due to the adjoint code.)
! DO JLEVG=NFLEVG-1,1,-1
!   DO JN=0,NSMAX
!     RDITG (JLEVG,JN)=MAX(RDITG (JLEVG,JN),RDITG (JLEVG+1,JN))
!   ENDDO
! ENDDO


!*       2.3   SLHD effect on spectral diffusion
!ZP1=9000._JPRB    ! for  90 hPa the diffusion is in full strength
ZP1=3500._JPRB    ! for  35 hPa the diffusion is in full strength
ZP2=21000._JPRB   ! for 210 hPa the diffusion is fully substituted by the SLHD

IF(LSLHD) THEN
  ! Temperature
  IF (LLSLHD_T) THEN
    DO JLEVG=1,NFLEVG
      ZMASK=MIN(1._JPRB,MAX(0._JPRB,ZP2-YRSTA%STPRE(JLEVG))/(ZP2-ZP1)) 
      ! now bounded to <1-SDRED,1>
      ZMASK=1._JPRB - SDRED + SDRED*ZMASK
      RDITG (JLEVG,0:NSMAX)=ZMASK*RDITG (JLEVG,0:NSMAX)
    ENDDO
  ENDIF
  ! All the other variables
  DO JLEV=1,NFLEVL
    ILEV=MYLEVS(JLEV)
    ZMASK=MIN(1._JPRB,MAX(0._JPRB,ZP2-YRSTA%STPRE(ILEV))/(ZP2-ZP1)) 
    ! now bounded to <1-SDRED,1>
    ZMASK=1._JPRB - SDRED + SDRED*ZMASK

    ! Reducing the standard diffusion
    IF (LLSLHD_W) THEN
      RDIDIV(JLEV,0:NSMAX)=ZMASK*RDIDIV(JLEV,0:NSMAX)
      RDIVOR(JLEV,0:NSMAX)=ZMASK*RDIVOR(JLEV,0:NSMAX)
    ENDIF
    IF (YQ%LSP .AND.LLSLHD_Q ) YRDYN%RDIGFL(JLEV,0:NSMAX,YQ%MPSP) = 0._JPRB
    IF (YO3%LSP.AND.LLSLHD_O3) YRDYN%RDIGFL(JLEV,0:NSMAX,YO3%MPSP)= 0._JPRB
    IF (LLSLHD_SPD) RDIPD(JLEV,0:NSMAX)= ZMASK*RDIPD(JLEV,0:NSMAX)
    IF (LLSLHD_SVD) RDIVD(JLEV,0:NSMAX)= ZMASK*RDIVD(JLEV,0:NSMAX)
  ENDDO

  ! Supporting diffusion
  IF (.NOT.  LLSPEC_VISCOSITY) THEN ! only applied for clasical spectral diffusion
    DO JLEV=1,NFLEVL

      ! vorticity and divergence
      IF (LLSLHD_W) THEN
        IF( LHDIFFM ) THEN
          DO JN=0,NSMAX
            RDSVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/ZZDIR/RDAMPVORS
            RDSDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/ZZDIR/RDAMPDIVS
          ENDDO
        ELSE
          IF (HDIRVOR > 1._JPRB) THEN
            DO JN=0,NSMAX
              RDSVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/HDIRVOR/RDAMPVORS
            ENDDO
          ENDIF
          IF (HDIRDIV > 1._JPRB) THEN
            DO JN=0,NSMAX
              RDSDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/HDIRDIV/RDAMPDIVS
            ENDDO
          ENDIF
        ENDIF
      ENDIF

      ! NH vertical divergence
      IF (LLSLHD_SVD) THEN
        IF( LHDIFFM ) THEN
          DO JN=0,NSMAX
            RDSVD(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/ZZDIR/RDAMPVDS
          ENDDO
        ELSE
          IF (HDIRDIV > 1._JPRB) THEN
            DO JN=0,NSMAX
              RDSVD(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV)/HDIRDIV/RDAMPVDS
            ENDDO
          ENDIF
        ENDIF
      ENDIF

    ENDDO  
  ENDIF

ENDIF

!*       2.4   Diagnostic of e-folding time:

  DO JL=NFLEVL,1,-1
    IL=MYLEVS(JL)
    IF (IL <= ISTDV2) THEN
      IF(RDIVOR(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLV=1.0_JPRB/RDIVOR(JL,NSMAX)/RHOUR
      ELSE
        ZEFOLV=0._JPRB
      ENDIF
      IF(RDIDIV(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLD=1.0_JPRB/RDIDIV(JL,NSMAX)/RHOUR
      ELSE
        ZEFOLD=0._JPRB
      ENDIF
      WRITE(NULOUT,*) '  E-FOLDING TIME FOR VORTICITY=',ZEFOLV,&
       & ' HOURS AT LEVEL ',IL  
      WRITE(NULOUT,*) '    FOR DIVERGENCE=',ZEFOLD
    ENDIF
  ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDF_EC',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUHDF_EC
