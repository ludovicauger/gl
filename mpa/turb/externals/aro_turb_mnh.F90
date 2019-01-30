!     ######spl
      SUBROUTINE  ARO_TURB_MNH( KKA,KKU,KKL,KLON,KLEV,KRR,KRRL,KRRI,KSV, &
                KTCOUNT, PTSTEP,                                      &
                PZZ, PZZF, PZZTOP,                                    &
                PRHODJ, PTHVREF,PRHODREF,HINST_SFU,HMF_UPDRAFT,       &
                PSFTH,PSFRV,PSFSV,PSFU,PSFV,                          &
                PPABSM,PUM,PVM,PWM,PTKEM,PEPSM,PSVM,PSRCM,            &
                PUT,PVT,PWT, PTHM,PRM,                                &
                PRUS,PRVS,PRWS,PRTHS,PRRS,PRSVS,PRTKES,PREPSS,        &
                PSIGS,OSUBG_COND,                                     &
                PFLXZTHVMF,PLENGTHM,PLENGTHH,MFMOIST,                 &
                PDRUS_TURB,PDRVS_TURB,                                &
                PDRTHLS_TURB,PDRRTS_TURB,PDRSVS_TURB,                 &
                PDP,PTP,PTPMF,PTDIFF,PTDISS,PEDR,YDDDH,YDLDDH,YDMDDH)


      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  * -  compute the turbulence sources and the TKE evolution for Arome
!!
!!
!!
!!    PURPOSE
!!    -------
!!      The purpose of this routine is to compute the turbulence sources
!!      and the TKE evolution for the Arome model
!!
!!
!!**  METHOD
!!    ------
!!      This routine calls the mesoNH turbulence scheme
!!      in its 1DIM configutation.
!!
!!
!!    EXTERNAL
!!    --------
!!      Subroutine TURB (routine de MesoNH)
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      Module MODD_PARAMETERS : contains declarations of parameter variables
!!         JPHEXT       : Horizontal external points number
!!         JPVEXT_TURB       : Vertical external points number
!!      Module MODD_CST
!!          XP00               ! Reference pressure
!!          XRD                ! Gaz  constant for dry air
!!          XCPD               ! Cpd (dry air)
!!
!!    REFERENCE
!!    ---------
!!
!!      Documentation AROME
!!
!!    AUTHOR
!!    ------
!!    S.Malardel and Y.Seity
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/03/03
!!      2012-02 Y. Seity,  add possibility to run with reversed vertical levels
!!      2015-07 Wim de Rooy  possibility to run with LHARATU=TRUE (Racmo turbulence scheme)
!!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CONF
USE MODD_CST
USE MODD_PARAMETERS

!
USE MODI_TURB
USE MODI_ADD_BOUNDS
!
USE DDH_MIX, ONLY  : TYP_DDH
USE YOMLDDH, ONLY  : TLDDH
USE YOMMDDH, ONLY  : TMDDH

!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
!
INTEGER,                  INTENT(IN)   :: KLON  !NPROMA under CPG
INTEGER,                  INTENT(IN)   :: KLEV  !Number of vertical levels
INTEGER,                  INTENT(IN)   :: KKA   !Index of point near ground
INTEGER,                  INTENT(IN)   :: KKU   !Index of point near top
INTEGER,                  INTENT(IN)   :: KKL   !vert. levels type 1=MNH -1=ARO
INTEGER,                  INTENT(IN)   :: KRR      ! Number of moist variables
INTEGER,                  INTENT(IN)   :: KRRL      ! Number of liquide water variables
INTEGER,                  INTENT(IN)   :: KRRI      ! Number of ice variables
INTEGER,                  INTENT(IN)   :: KSV     ! Number of passive scalar
INTEGER,                  INTENT(IN)   :: KTCOUNT  ! Temporal loop counter

CHARACTER (LEN=4), INTENT(IN)     :: HMF_UPDRAFT   ! Type of mass flux scheme
REAL,                     INTENT(IN)   :: PTSTEP   ! Time step
!
!
REAL, DIMENSION(KLON,1,KLEV),   INTENT(IN)   :: PZZ     ! Height of layer boundaries
REAL, DIMENSION(KLON,1,KLEV),   INTENT(IN)   :: PZZF    ! Height of level
REAL, DIMENSION(KLON),          INTENT(IN)   :: PZZTOP  ! Height of highest level

REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT)   :: PRHODJ  !Dry density * Jacobian
! MFMOIST used in case LHARATU=TRUE
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT)   :: MFMOIST  !Moist mass flux from Dual scheme
REAL, DIMENSION(KLON,1,KLEV), INTENT(INOUT)     ::  PTHVREF   ! Virtual Potential
                                        ! Temperature of the reference state
REAL, DIMENSION(KLON,1,KLEV), INTENT(INOUT)     ::  PRHODREF  ! dry density of the
                                        ! reference state
CHARACTER(LEN=1)           , INTENT(IN)   ::  HINST_SFU    ! temporal location of the
                                                      ! surface friction flux
!
REAL, DIMENSION(KLON,1),   INTENT(INOUT)      ::  PSFTH,PSFRV
! normal surface fluxes of theta and Rv
REAL, DIMENSION(KLON,1),   INTENT(INOUT)      ::   PSFU,PSFV
! normal surface fluxes of (u,v) parallel to the orography
REAL, DIMENSION(KLON,1,KSV), INTENT(INOUT)      ::  PSFSV
! normal surface fluxes of Scalar var.
!
!    prognostic variables at t- deltat
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PPABSM      ! Pressure at time t-1
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PUM,PVM,PWM ! wind components
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PTKEM       ! TKE
REAL, DIMENSION(0,0,0),   INTENT(INOUT) ::  PEPSM       ! dissipation of TKE
REAL, DIMENSION(KLON,1,KLEV,KSV), INTENT(INOUT) ::  PSVM        ! passive scal. var.
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PSRCM       ! Second-order flux
                      ! s'rc'/2Sigma_s2 at time t-1 multiplied by Lambda_3
!
REAL, DIMENSION(KLON,1,KLEV), INTENT(INOUT)   ::  PUT,PVT,PWT ! Wind  at t
!
! PLENGTHM, PLENGTH used in case LHARATU=true
REAL, DIMENSION(KLON,1,KLEV), INTENT(INOUT)   :: PLENGTHM, PLENGTHH  ! length scales vdfexcu

!
!   thermodynamical variables which are transformed in conservative var.
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PTHM       ! pot. temp.
REAL, DIMENSION(KLON,1,KLEV,KRR), INTENT(INOUT) ::  PRM         ! mixing ratio
!
! sources of momentum, conservative potential temperature, Turb. Kin. Energy,
! TKE dissipation
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PRUS,PRVS,PRWS,PRTHS,PRTKES
REAL, DIMENSION(0,0,0)        , INTENT(INOUT) ::PREPSS
! Source terms for all water kinds, PRRS(:,:,:,1) is used for the conservative
! mixing ratio
REAL, DIMENSION(KLON,1,KLEV,KRR), INTENT(INOUT) ::  PRRS
! Source terms for all passive scalar variables
REAL, DIMENSION(KLON,1,KLEV,KSV), INTENT(INOUT) ::  PRSVS
! Sigma_s at time t+1 : square root of the variance of the deviation to the
! saturation
REAL, DIMENSION(KLON,1,KLEV), INTENT(OUT)     ::  PSIGS
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRUS_TURB   ! evolution of rhoJ*U   by turbulence only
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRVS_TURB   ! evolution of rhoJ*V   by turbulence only
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRTHLS_TURB ! evolution of rhoJ*thl by turbulence only
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRRTS_TURB  ! evolution of rhoJ*rt  by turbulence only
REAL, DIMENSION(:,:,:,:), INTENT(OUT)   ::  PDRSVS_TURB  ! evolution of rhoJ*Sv  by turbulence only
REAL, DIMENSION(:,:,:), INTENT(INOUT)      ::  PFLXZTHVMF
REAL, DIMENSION(KLON,1,KLEV),   INTENT(INOUT) ::  PEDR       ! EDR
!
LOGICAL , INTENT(IN)                            ::  OSUBG_COND   ! switch
!                                                !for SUBGrid CONDensation
REAL, DIMENSION(KLON,1,KLEV),  INTENT(OUT)   :: PDP, PTP, PTPMF, PTDIFF, PTDISS
!                                                !for TKE DDH budgets
!
TYPE(TYP_DDH), INTENT(INOUT)   :: YDDDH
TYPE(TLDDH),   INTENT(IN)      :: YDLDDH
TYPE(TMDDH),   INTENT(IN)      :: YDMDDH
!
!
!*       0.2   Declarations of local variables :
!
INTEGER :: JRR,JSV       ! Loop index for the moist and scalar variables
INTEGER :: IIB           !  Define the physical domain
INTEGER :: IIE           !
INTEGER :: IJB           !
INTEGER :: IJE           !
INTEGER :: IKB           !
INTEGER :: IKE           !
INTEGER :: IKTB          !
INTEGER :: IKTE          !
INTEGER :: IKT           !
INTEGER :: JL, JK, JLON
!
INTEGER ::II
!
!
INTEGER       :: IMI           ! model index number

CHARACTER(LEN=4),DIMENSION(2)  :: HLBCX, HLBCY  ! X- and Y-direc LBC

INTEGER       :: ISPLIT        ! number of time-splitting

LOGICAL       ::  OCLOSE_OUT   ! Conditional closure of
                                                   ! the OUTPUT FM-file
LOGICAL       ::  OTURB_FLX    ! switch to write the
                               ! turbulent fluxes in the syncronous FM-file
LOGICAL       ::  OTURB_DIAG   ! switch to write some
                               ! diagnostic fields in the syncronous FM-file
LOGICAL       ::  ORMC01       ! switch for RMC01 lengths in SBL

CHARACTER(LEN=4)   ::  HTURBDIM     ! dimensionality of the
                               ! turbulence scheme
CHARACTER(LEN=4)   ::  HTURBLEN     ! kind of mixing length

REAL          ::  ZIMPL        ! degree of implicitness

CHARACTER(LEN=4)   ::  HFMFILE      ! Name of the output
                                    ! FM-file
CHARACTER(LEN=4)   ::  HLUOUT       ! Output-listing name for
                                    ! model n
!
REAL, DIMENSION(KLON,1,KLEV+2)   :: ZDXX,ZDYY,ZDZZ,ZDZX,ZDZY
                                        ! metric coefficients
REAL, DIMENSION(KLON,1)     ::  ZDIRCOSXW, ZDIRCOSYW, ZDIRCOSZW
! Director Cosinus along x, y and z directions at surface w-point
REAL, DIMENSION(KLON,1)     ::  ZCOSSLOPE       ! cosinus of the angle
                                 ! between i and the slope vector
REAL, DIMENSION(KLON,1)     ::  ZSINSLOPE       ! sinus of the angle
                                 ! between i and the slope vector

REAL,DIMENSION(KLON,1,KLEV+2)         :: ZCEI
REAL                                  :: ZCEI_MIN,ZCEI_MAX,ZCOEF_AMPL_SAT
REAL, DIMENSION(:,:), ALLOCATABLE  :: ZBL_DEPTH, ZSBL_DEPTH
REAL,DIMENSION(KLON,1,KLEV+2)         :: ZWTH       ! heat flux
REAL,DIMENSION(KLON,1,KLEV+2)         :: ZWRC       ! cloud water flux
REAL,DIMENSION(KLON,1,KLEV+2,KSV)     :: ZWSV,ZSVM,ZRSVS,ZDRSVS_TURB       ! scalar flux
REAL,DIMENSION(KLON,1,KLEV+2)         :: ZZZ        ! Local value of PZZ
REAL,DIMENSION(KLON,1,KLEV+2)         :: ZRHODJ,ZTHVREF,ZRHODREF,ZPABSM,ZUM,&
  & ZVM,ZWM,ZTKEM,ZSRCM,ZUT,ZVT,ZWT,ZTHM,ZRUS,ZRVS,ZRWS,ZRTHS,ZRTKES,ZSIGS,&
  & ZDRUS_TURB,ZDRVS_TURB,ZDRTHLS_TURB,ZFLXZTHVMF,ZDRRTS_TURB,ZDP,ZTP,ZTPMF,&
  & ZTDIFF,ZTDISS,ZEDR,ZLENGTHM,ZLENGTHH,ZMFMOIST
REAL,DIMENSION(KLON,1,KLEV+2,KRR)     :: ZRM,ZRRS
!
!
!------------------------------------------------------------------------------
!
!*       1.     PRELIMINARY COMPUTATIONS
!               ------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_TURB_MNH',0,ZHOOK_HANDLE)
IIB=1+JPHEXT
IIE=SIZE(PZZ,1) - JPHEXT
IJB=1+JPHEXT
IJE=SIZE(PZZ,2) - JPHEXT
IKTB=1+JPVEXT_TURB
IKT=SIZE(PZZ,3)+2*JPVEXT_TURB
IKTE=IKT - JPVEXT_TURB
IKB=KKA+JPVEXT_TURB*KKL
IKE=KKU-JPVEXT_TURB*KKL

!
!
!------------------------------------------------------------------------------
!
!*       2.   INITIALISATION (CAS DU MODELE 1D)
!
!             ---------------------------------
! Numero du modele si grid nestind, toujours egal a 1
IMI=1

! Type de condition � la limite. En 1D, sans importance. A etudier en 3D.
HLBCX(1)='CYCL'
HLBCX(2)='CYCL'
HLBCY(1)='CYCL'
HLBCY(2)='CYCL'

! en dur a 1 dans MNH
ISPLIT=1

! pour ecriture et diagnostic dans mesoNH, � priori les switches toujours � .F.
OCLOSE_OUT=.FALSE.
HFMFILE=' '
HLUOUT= ' '
OTURB_FLX=.FALSE.
OTURB_DIAG=.FALSE.

! a mettre en namelist
ORMC01=.FALSE.


IF (ORMC01) THEN
  ALLOCATE(ZBL_DEPTH(size(PSFSV,1),size(PSFSV,2)) )
  ALLOCATE(ZSBL_DEPTH(size(PSFSV,1),size(PSFSV,2)) )
ELSE
  ALLOCATE(ZBL_DEPTH(0,0) )
  ALLOCATE(ZSBL_DEPTH(0,0))
ENDIF


HTURBDIM='1DIM'
HTURBLEN='BL89'

ZIMPL=1.


! tableaux qui devront etre initialis�s plus en amont dans Aladin 3D s'il n'existent pas d�ja.

ZDXX(:,:,:)=1.
ZDYY(:,:,:)=1.
ZDZX(:,:,:)=0.
ZDZY(:,:,:)=0.

! tableau a recalculer a chaque pas de temps
! attention, ZDZZ est l'altitude entre deux niveaux (et pas l'�paisseur de la couche)

!WRITE(20,*)'sous aro_turb_mnh PZZF', PZZF(1,1,58:60)
!WRITE(20,*)'sous aro_turb_mnh PZZ', PZZ(1,1,58:60)



DO JL = IIB,IIE
   DO JK = 2 , KLEV+1
      ZZZ(JL,1,JK)=PZZ(JL,1,JK-1)
   ENDDO
   ZZZ(JL,1,1) = PZZTOP(JL)
   ZZZ(JL,1,KLEV+2) = 2*PZZ(JL,1,KLEV)-PZZ(JL,1,KLEV-1)
ENDDO


DO JL = IIB,IIE
   DO JK = 2 , KLEV
      ZDZZ(JL,1,JK)=PZZF(JL,1,JK-1)-PZZF(JL,1,JK)
   ENDDO
   ZDZZ(JL,1,1)=ZZZ(JL,1,KKU)-ZZZ(JL,1,IKE)
   ZDZZ(JL,1,KLEV+2)=-999.
   ZDZZ(JL,1,KLEV+1)=PZZF(JL,1,KLEV)-(1.5*ZZZ(JL,1,KLEV+1)-0.5*ZZZ(JL,1,KLEV))
ENDDO

! tableaux qui devront etre initialis�s plus en amont dans Aladin s'il
! n'existent pas d�ja. Dans le cas du 1D, il n'y a pas de relief,
!  ils ont donc des valeurs triviales.
ZDIRCOSXW(:,:)=1.
ZDIRCOSYW(:,:)=1.
ZDIRCOSZW(:,:)=1.
ZCOSSLOPE(:,:)=1.
ZSINSLOPE(:,:)=0.


!------------------------------------------------------------------------------
!
!
!*       3.   Add 2*JPVEXT_TURB values on the vertical
!
!
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRHODJ,ZRHODJ)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PTHVREF,ZTHVREF)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRHODREF,ZRHODREF)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PPABSM,ZPABSM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PUM,ZUM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PVM,ZVM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PWM,ZWM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PTKEM,ZTKEM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PSRCM,ZSRCM)
ZSRCM(:,:,1)=0.
ZSRCM(:,:,KLEV+2)=0.
CALL ADD_BOUNDS(1,KLON,KLEV,1,PUT,ZUT)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PVT,ZVT)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PWT,ZWT)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PTHM,ZTHM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRUS,ZRUS)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRVS,ZRVS)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRWS,ZRWS)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRTHS,ZRTHS)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PRTKES,ZRTKES)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PFLXZTHVMF,ZFLXZTHVMF)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PLENGTHM,ZLENGTHM)
CALL ADD_BOUNDS(1,KLON,KLEV,1,PLENGTHH,ZLENGTHH)
CALL ADD_BOUNDS(1,KLON,KLEV,1,MFMOIST,ZMFMOIST)
!PLENGTHM,PLENGTHH MFMOIST
DO JRR=1,KRR
  CALL ADD_BOUNDS(1,KLON,KLEV,1,PRM(:,:,:,JRR),ZRM(:,:,:,JRR))
  CALL ADD_BOUNDS(1,KLON,KLEV,1,PRRS(:,:,:,JRR),ZRRS(:,:,:,JRR))
!  ZRM(:,:,KKU,JRR)=0.
!  ZRM(:,:,IKB,JRR)=0.
ENDDO
DO JSV=1,KSV
  CALL ADD_BOUNDS(1,KLON,KLEV,1,PSVM(:,:,:,JSV),ZSVM(:,:,:,JSV))
  CALL ADD_BOUNDS(1,KLON,KLEV,1,PRSVS(:,:,:,JSV),ZRSVS(:,:,:,JSV))
ENDDO



!------------------------------------------------------------------------------
!
!
!*       4.   MULTIPLICATION PAR RHODJ
!             POUR OBTENIR LES TERMES SOURCES DE MESONH
!
!             -----------------------------------------------

!        WRITE (15,*)'PRUS debut AC_TURB_MNH=',PRUS
!        WRITE (15,*)'PRVS debut AC_TURB_MNH=',PRVS
!        WRITE (15,*)'PRWS debut AC_TURB_MNH=',PRWS
!        WRITE (15,*)'PRTHS debut AC_TURB_MNH=',PRTHS
!        WRITE (15,*)'PRRS debut AC_TURB_MNH=',PRRS
!        WRITE (15,*)'PRHODJ debut AC_TURB_MNH=',PRHODJ



ZRUS(:,:,:) = ZRUS(:,:,:)*ZRHODJ(:,:,:)
ZRVS(:,:,:) = ZRVS(:,:,:)*ZRHODJ(:,:,:)
ZRWS(:,:,:) = ZRWS(:,:,:)*ZRHODJ(:,:,:)
ZRTHS(:,:,:) = ZRTHS(:,:,:)*ZRHODJ(:,:,:)

DO JRR=1,KRR
  ZRRS(:,:,:,JRR) = ZRRS(:,:,:,JRR)*ZRHODJ(:,:,:)
END DO
DO JSV=1,SIZE(PRSVS,4)
  ZRSVS(:,:,:,JSV) = ZRSVS(:,:,:,JSV)*ZRHODJ(:,:,:)
END DO

ZRTKES(:,:,:)=ZRTKES(:,:,:)*ZRHODJ(:,:,:)

!#cjfeIF (SIZE(PREPSS,1) /= 0) PREPSS(:,:,:) = PREPSS(:,:,:)*PRHODJ(:,:,:)


!
!
!------------------------------------------------------------------------------
!
!
!*       5.   APPEL DE LA TURBULENCE MESONH
!
!         ---------------------------------
!pour AROME, on n'utilise pas les modifs de Mireille pour la turb au bord des nuages
ZCEI_MAX=1.0
ZCEI_MIN=0.0
ZCEI=0.0
ZCOEF_AMPL_SAT=0.0

CALL TURB (KLEV+2,1,KKL,IMI, KRR, KRRL, KRRI, HLBCX, HLBCY, ISPLIT,IMI, &
   & OCLOSE_OUT,OTURB_FLX,OTURB_DIAG,OSUBG_COND,ORMC01,    &
   & HTURBDIM,HTURBLEN,'NONE','NONE', HINST_SFU,           &
   & HMF_UPDRAFT,ZIMPL,                                    &
   & 2*PTSTEP, 2*PTSTEP, 2*PTSTEP,                         &
   & HFMFILE,HLUOUT,ZDXX,ZDYY,ZDZZ,ZDZX,ZDZY,ZZZ,          &
   & ZDIRCOSXW,ZDIRCOSYW,ZDIRCOSZW,ZCOSSLOPE,ZSINSLOPE,    &
   & ZRHODJ,ZTHVREF,ZRHODREF,                              &
   & PSFTH,PSFRV,PSFSV,PSFU,PSFV,                          &
   & ZPABSM,ZUM,ZVM,ZWM,ZTKEM,ZSVM,ZSRCM,                  &
   & ZLENGTHM,ZLENGTHH,ZMFMOIST,                           &
   & ZBL_DEPTH,ZSBL_DEPTH,                                 &
   & ZUT,ZVT,ZWT,ZCEI,ZCEI_MIN,ZCEI_MAX,ZCOEF_AMPL_SAT,    &
   & ZTHM,ZRM, &
   & ZRUS,ZRVS,ZRWS,ZRTHS,ZRRS,ZRSVS,ZRTKES,ZSIGS,         &
   & ZDRUS_TURB,ZDRVS_TURB,                                &
   & ZDRTHLS_TURB,ZDRRTS_TURB,ZDRSVS_TURB,                 &
   & ZFLXZTHVMF,ZWTH,ZWRC,ZWSV,ZDP,ZTP,ZTPMF,ZTDIFF,       &
   & ZTDISS,ZEDR,YDDDH,YDLDDH,YDMDDH)
!
!
!------------------------------------------------------------------------------
!
!
!*       5.   DIVISION PAR RHODJ DES TERMES SOURCES DE MESONH
!             (on obtient des termes homog�nes � des tendances)
!
!         -----------------------------------------------

ZRUS(:,:,:) = ZRUS(:,:,:)/ZRHODJ(:,:,:)
ZRVS(:,:,:) = ZRVS(:,:,:)/ZRHODJ(:,:,:)
ZRTHS(:,:,:) = ZRTHS(:,:,:)/ZRHODJ(:,:,:)
ZDRUS_TURB(:,:,:)=ZDRUS_TURB(:,:,:)/ZRHODJ(:,:,:)
ZDRVS_TURB(:,:,:)=ZDRVS_TURB(:,:,:)/ZRHODJ(:,:,:)
ZDRTHLS_TURB(:,:,:)=ZDRTHLS_TURB(:,:,:)/ZRHODJ(:,:,:)
ZDRRTS_TURB(:,:,:)=ZDRRTS_TURB(:,:,:)/ZRHODJ(:,:,:)

DO JRR=1,KRR
  ZRRS(:,:,:,JRR) = ZRRS(:,:,:,JRR)/ZRHODJ(:,:,:)
END DO

IF (SIZE(PRSVS,4) /= 0) THEN
  DO JSV=1,SIZE(PRSVS,4)
    ZDRSVS_TURB(:,:,:,JSV) = ZDRSVS_TURB(:,:,:,JSV)/ZRHODJ(:,:,:)
    ZRSVS(:,:,:,JSV) = ZRSVS(:,:,:,JSV)/ZRHODJ(:,:,:)
  END DO
ENDIF

ZRTKES(:,:,:)=ZRTKES(:,:,:)/ZRHODJ(:,:,:)

CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRUS,ZRUS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRVS,ZRVS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRWS,ZRWS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRTHS,ZRTHS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PTHM,ZTHM)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDRUS_TURB,ZDRUS_TURB)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDRVS_TURB,ZDRVS_TURB)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDRTHLS_TURB,ZDRTHLS_TURB)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDRRTS_TURB,ZDRRTS_TURB)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PSIGS,ZSIGS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRTKES,ZRTKES)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDP,ZDP)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PTP,ZTP)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PTPMF,ZTPMF)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PTDIFF,ZTDIFF)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PTDISS,ZTDISS)
CALL ADD_BOUNDS(1,KLON,KLEV,-1,PEDR,ZEDR)
DO JRR=1,KRR
  CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRRS(:,:,:,JRR),ZRRS(:,:,:,JRR))
  CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRM(:,:,:,JRR),ZRM(:,:,:,JRR))
ENDDO
DO JSV=1,KSV
  CALL ADD_BOUNDS(1,KLON,KLEV,-1,PDRSVS_TURB(:,:,:,JSV),ZDRSVS_TURB(:,:,:,JSV))
  CALL ADD_BOUNDS(1,KLON,KLEV,-1,PRSVS(:,:,:,JSV),ZRSVS(:,:,:,JSV))
ENDDO

!#cjfeIF (SIZE(PREPSS,1) /= 0) PREPSS(:,:,:) = PREPSS(:,:,:)/PRHODJ(:,:,:)


DEALLOCATE(ZBL_DEPTH)
DEALLOCATE(ZSBL_DEPTH)

IF (LHOOK) CALL DR_HOOK('ARO_TURB_MNH',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_TURB_MNH
