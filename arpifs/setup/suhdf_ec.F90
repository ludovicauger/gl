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
!          (copied from *SUDYN* without any change)

!         Some remarks:
!          - The code of suhdf.F90 is valid for ARPEGE, the corresponding
!            code for ALADIN is computed in suehdf.F90 (project ALD).
!          - the vertical profile computed in Z_PDILEV and Z_PDILEV_VOR
!            is significantly different between ECMWF and METEO-FRANCE.
!            Z_PDILEV_VOR is not used at ECMWF (because in this case
!            it is always equal to Z_PDILEV, so only Z_PDILEV is used in
!            this case).
!          - There are some differences between the way of computing
!            Z_PDILEV and Z_PDILEV_VOR between ARPEGE and ALADIN: in ALADIN 
!            there is only a subset of options available, which match
!            Z_PDILEV=Z_PDILEV_VOR, so Z_PDILEV is used (in suehdf.F90) but
!            not Z_PDILEV_VOR.
!          - For GFL variables, the old passive scalars are now considered
!            as obsolete features, and there are not any longer diffused;
!            GFL variables other than "q" and "O3" are not diffused.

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
!      G. Radnoti CNRM/GMAP MICECO
!      Original : 92-12-24

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud     : 03-08-01 GFL introduction
!      F. Vana and K. YESSAD: 03-08-25 new vertical profile of diffusion
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.YESSAD (Dec 2003): cleaning horizontal diffusion.
!      F. Vana and K. Yessad: modify diffusion when LSLHD=T.
!      K. Yessad: (jul 2004) bound the increase of hor diffusion
!       in the upper stratosphere.
!      F. Vana : (Nov-2004) avoiding double division of RRDXTAU
!      F. Vana : (Feb-2005) split of the global LSLHD key + cleaning
!      K. Yessad 08-Feb-2005: horizontal diffusion for NH variables (case c=1)
!      K. Yessad (Aug 2005): calculation of RCORDI... moved in SURCORDI.
!      K. Yessad (Aug 2005): calculation of RKRF moved in SURAYFRIC.
!      R. El Khatib 28-Jul-2006 Porting to NEC
!      N. Wedi (Nov 2007): adapt HD for NH model at ECMWF
!      F. Vana  13-Jan-2009 : removed argument + recognized LSLHD_STATIC
!      F. Vana  22-Feb-2011 : SLHD extensnion to LECMWF=.T. code
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMCST   , ONLY : RA
USE YOMDIM   , ONLY : NDLON    ,NFLEVL   ,NFLEVG   ,NSMAX   ,LSPT
USE YOMGEM   , ONLY : YRVAB
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_T  ,LSLHD_SVD,LSLHD_SPD,&
 & LSLHD_STATIC ,LSLHD
USE YOMDYNDIFF , ONLY : LGPSTRESS, LHDIFFM, NDIFFACT
USE YOMDYN   , ONLY : RDIVOR    ,RDIDIV   ,RDITG    ,RDIGFL   ,&
 & RDIPD    ,RDIVD    ,RDISP    ,RDSVOR   ,RDSDIV   ,RDSVD    ,&
 & NSREFDH  ,REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
 & HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRSP   ,&
 & HRDIRVOR ,HRDIRDIV ,HRDIRT   ,&
 & HRDIRQ   ,HRDIRO3  ,HRDIRPD  ,HRDIRVD  ,HRDIRSP  ,&
 & FRANDH   ,SLEVDH   ,SLEVDH2  ,SLEVDH3  ,&
 & HRDSRVOR ,HRDSRDIV ,HRDSRVD  ,REXPDHS  ,SLEVDHS  ,SLEVDHS2 ,SDRED, TSTEP
USE YOMSTA   , ONLY : STPRE
USE YOMMP    , ONLY : MYLEVS
USE YOM_YGFL , ONLY : YQ        ,YO3      ,YQ_NL    ,YO3_NL

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZPRESH(0:NFLEVG)
REAL(KIND=JPRB) :: Z_PDILEV_VOR(NFLEVG)
REAL(KIND=JPRB) :: Z_PDILEV(NFLEVG)
REAL(KIND=JPRB) :: Z_PDILEV_SLD(NFLEVG)

INTEGER(KIND=JPIM) :: IL, ILEV, INSDH, ISTDV2, JL, JLEV, JLEVG, JN

LOGICAL :: LLGRID, LLMESO, LLSLHD_W  ,LLSLHD_T  ,LLSLHD_Q  ,LLSLHD_O3 ,&
 & LLSLHD_SVD ,LLSLHD_SPD ,LLSLHD

REAL(KIND=JPRB) :: ZBDH, ZBDHVOR,&
 & ZDILEV, ZEFOLD, ZEFOLV, ZENSTDF, ZEPS, ZP1DH, &
 & ZP2DH, ZPKDH, ZPKDH_REF, ZPKDH_SLHD, &
 & ZPKDHVOR, ZPKDHVOR_REF, ZPKDHVOR_SLHD, ZPRES, ZZDIR
REAL(KIND=JPRB) :: ZLSL_T, ZLSL_W, ZLSL_SPD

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
REAL(KIND=JPRB) :: PDISPVOR
INTEGER(KIND=JPIM) :: KL, KMAX, KN
REAL(KIND=JPRB) :: PEXPDH
REAL(KIND=JPRB) :: PLSL

! * HORIZONTAL DIFFUSION SHAPE FUNCTIONS:
PDISPE(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))-FRANDH)&
 & /(1.0_JPRB-FRANDH) ) )**PEXPDH  
PDISPVOR(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(MAX(0.0_JPRB,REAL(KN*(KN+1)-MIN(REAL(KMAX,JPRB),2.0_JPRB),JPRB) &
 & /REAL(KMAX*(KMAX+1)-MIN(REAL(KMAX,JPRB),2.0_JPRB),JPRB))) &
 & -FRANDH)&
 & /(1.0_JPRB-FRANDH) ) )**PEXPDH  
! modified
PDISPEL(KN,KMAX,PEXPDH,KL,PLSL)=&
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
 & **(PEXPDH    )*MAX(0.0_JPRB,1.0_JPRB-PLSL*SDRED)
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

IF (LHOOK) CALL DR_HOOK('SUHDF_EC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

LLSPEC_VISCOSITY=LGPSTRESS
! * 1.1: Initialization of SLHD keys

LLSLHD    = (.NOT.LSLHD_STATIC) .AND. LSLHD
LLSLHD_W  = (.NOT.LSLHD_STATIC) .AND. LSLHD_W
LLSLHD_T  = (.NOT.LSLHD_STATIC) .AND. LSLHD_T
LLSLHD_Q  = (.NOT.LSLHD_STATIC) .AND. YQ_NL%LSLHD
LLSLHD_O3 = (.NOT.LSLHD_STATIC) .AND. YO3_NL%LSLHD
LLSLHD_SVD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SVD
LLSLHD_SPD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SPD

ZLSL_W=0._JPRB
IF (LLSLHD_W) ZLSL_W=1._JPRB
ZLSL_SPD=0._JPRB
IF (LLSLHD_SPD) ZLSL_SPD=1._JPRB
ZLSL_T=0._JPRB
IF (LLSLHD_T) ZLSL_T=1._JPRB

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
      Z_PDILEV_SLD(JLEV)=MAX(MAX(0.0_JPRB,1.0_JPRB-SDRED),ZDILEV)
    ENDDO
    WRITE(NULOUT,'(A/(5E24.14))') ' Z_PDILEV: ',(Z_PDILEV(JLEV),JLEV=1,NFLEVG)
  ELSE
    DO JLEV=1,NFLEVG
      Z_PDILEV(JLEV)=MIN(16._JPRB,ZENSTDF**MAX(0,ISTDV2-JLEV))
      Z_PDILEV_SLD(JLEV)=MIN(16._JPRB,MAX(0.0_JPRB,ZENSTDF**MAX(0,ISTDV2-JLEV) -SDRED))
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!*       2.    MAIN HORIZONTAL DIFFUSION.
!              --------------------------

LLGRID=NSMAX > (NDLON+3)/3
WRITE(NULOUT,*) ' SUHDF_EC, LLGRID=',LLGRID,' NSMAX=',NSMAX,' NDLON=',NDLON
IF(ALLOCATED(RDIGFL)) RDIGFL(:,:,:) = 0.0_JPRB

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
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRVOR
          ENDIF
          IF(HDIRDIV > 1.0_JPRB) THEN
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
              ELSE
                IF(NSMAX > 200) THEN
                  RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRDIV
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRDIV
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
                IF(NSMAX > 200) THEN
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
            RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/ZZDIR
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/ZZDIR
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
          RDIGFL(JLEV,JN,YQ%MPSP)= 0.0_JPRB
        ENDIF
        IF (YO3%LSP) THEN
          RDIGFL(JLEV,JN,YO3%MPSP)= 0.0_JPRB
        ENDIF
 
      ENDDO

      ! linear diffusion on T        
      DO JLEVG=1,NFLEVG
        IF( Z_PDILEV(JLEVG) > 1.0_JPRB ) THEN
          IF(HDIRT  > 1.0_JPRB) THEN
            RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG,ZLSL_T)/HDIRT
          ELSE
            RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)/HDIRVOR
          ENDIF
        ELSE ! outside sponge 
          IF( LHDIFFM .AND. .NOT.  LLSPEC_VISCOSITY ) THEN
            RDITG (JLEVG,JN) = PDISPEL(JN,NSMAX,REXPDH,JLEVG,ZLSL_T)/ZZDIR
          ELSE
            RDITG (JLEVG,JN) = 0.0_JPRB
          ENDIF
        ENDIF
      ENDDO

      ! linear diffusion on ps
      RDISP(JN)=0.0_JPRB

    ENDDO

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
            RDIGFL(JLEV,JN,YQ%MPSP)= 0.0_JPRB
          ENDIF
          IF (YO3%LSP) THEN
            RDIGFL(JLEV,JN,YO3%MPSP)= 0.0_JPRB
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
            RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRVOR
          ELSE
            RDIVOR(JLEV,JN)=0.0_JPRB
          ENDIF
          IF(HDIRDIV > 1.0_JPRB) THEN
            IF(LLMESO) THEN
              IF(NFLEVG == 91) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                 & PDISPEX_L91(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSEIF(NFLEVG == 137) THEN
                RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                 & PDISPEX_L137(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
              ELSE
                IF(NSMAX > 200) THEN
                  RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)+&
                   & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRDIV
                ENDIF
              ENDIF
            ELSE
              RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_W)/HDIRDIV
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
                IF(NSMAX > 200) THEN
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
              IF (LLSLHD_Q) THEN
                RDIGFL(JLEV,JN,YQ%MPSP)= &
                 & Z_PDILEV_SLD(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRQ
              ELSE
                RDIGFL(JLEV,JN,YQ%MPSP)= &
                 & Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRQ
              ENDIF
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > 1.0_JPRB) THEN
              IF (LLSLHD_O3) THEN
                RDIGFL(JLEV,JN,YO3%MPSP)= &
                 & Z_PDILEV_SLD(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRO3
              ELSE
                RDIGFL(JLEV,JN,YO3%MPSP)= &
                 & Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRO3
              ENDIF
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF(HDIRPD > 1.0_JPRB) THEN
              RDIPD(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV,ZLSL_SPD)/HDIRPD
            ELSE
              RDIPD(JLEV,JN)=0.0_JPRB
            ENDIF
          ! This is not very nice with respect to SLHD as it implicitly
          !   assumes LSLHD_W=LSLHD_SVD (which is in a way the most logical
          !   option but still bypassing totally the setup.
            RDIVD(JLEV,JN)=RDIDIV(JLEV,JN)
          ENDIF
          ! Supporting diffusion when SLHD
          !  here only complying with the modern setup
          IF (LLSLHD_W) THEN
            RDSVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV,0._JPRB)*HRDSRVOR
            RDSDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV,0._JPRB)*HRDSRDIV
          ENDIF
          IF (LLSLHD_SVD) THEN
            RDSVD(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDHS,ILEV,0._JPRB)*HRDSRVD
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
          RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG,ZLSL_T)/HDIRT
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

!*       2.4   Diagnostic of e-folding time:

  DO JL=NFLEVL,1,-1
    IL=MYLEVS(JL)
    IF (IL <= ISTDV2) THEN
      IF(RDIVOR(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLV=1.0_JPRB/RDIVOR(JL,NSMAX)/3600._JPRB
      ELSE
        ZEFOLV=0._JPRB
      ENDIF
      IF(RDIDIV(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLD=1.0_JPRB/RDIDIV(JL,NSMAX)/3600._JPRB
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
END SUBROUTINE SUHDF_EC
