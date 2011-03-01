!     ######spl
      SUBROUTINE  ARO_TURB_MNH( KLON,KLEV, KRR, KRRL, KRRI,KSV,        &
                KTCOUNT, PTSTEP,                                      &
                PZZ, PZZF,                                            &
                PRHODJ, PTHVREF,PRHODREF,HINST_SFU,                   &
                PSFTH,PSFRV,PSFSV,PSFU,PSFV,                          &
                PPABSM,PUM,PVM,PWM,PTKEM,PEPSM,PSVM,PSRCM,            &
                PUT,PVT,PWT, PTHM,PRM,                                &
                PRUS,PRVS,PRWS,PRTHS,PRRS,PRSVS,PRTKES,PREPSS,        &
                PSIGS,OSUBG_COND,                                     &
                PDRUS_TURB,PDRVS_TURB,                                &
                PDRTHLS_TURB,PDRRTS_TURB,PDRSVS_TURB,                 &
                PFLXZTHVMF,PWTH,PWRC,PWSV)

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
!!         JPVEXT       : Vertical external points number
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
!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
!
INTEGER,                  INTENT(IN)   :: KLON     !NPROMA under CPG
INTEGER,                  INTENT(IN)   :: KLEV     !Number of vertical levels 
INTEGER,                  INTENT(IN)   :: KRR      ! Number of moist variables 
INTEGER,                  INTENT(IN)   :: KRRL      ! Number of liquide water variables 
INTEGER,                  INTENT(IN)   :: KRRI      ! Number of ice variables 
INTEGER,                  INTENT(IN)   :: KSV     ! Number of passive scalar 
INTEGER,                  INTENT(IN)   :: KTCOUNT  ! Temporal loop counter


REAL,                     INTENT(IN)   :: PTSTEP   ! Time step          
!
!
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PZZ     ! Height of layer boundaries 
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PZZF    ! Height of level

REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PRHODJ  !Dry density * Jacobian
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(IN)     ::  PTHVREF   ! Virtual Potential
                                        ! Temperature of the reference state
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(IN)     ::  PRHODREF  ! dry density of the 
                                        ! reference state
CHARACTER*1           , INTENT(IN)   ::  HINST_SFU    ! temporal location of the
                                                      ! surface friction flux
!
REAL, DIMENSION(KLON,1),   INTENT(IN)      ::  PSFTH,PSFRV   
! normal surface fluxes of theta and Rv 
REAL, DIMENSION(KLON,1),   INTENT(IN)      ::   PSFU,PSFV
! normal surface fluxes of (u,v) parallel to the orography 
REAL, DIMENSION(KLON,1,KSV), INTENT(IN)      ::  PSFSV
! normal surface fluxes of Scalar var. 
!
!    prognostic variables at t- deltat
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN) ::  PPABSM      ! Pressure at time t-1
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN) ::  PUM,PVM,PWM ! wind components
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN) ::  PTKEM       ! TKE
REAL, DIMENSION(0,0,0),   INTENT(IN) ::  PEPSM       ! dissipation of TKE
REAL, DIMENSION(KLON,1,KLEV+2,KSV), INTENT(IN) ::  PSVM        ! passive scal. var.
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN) ::  PSRCM       ! Second-order flux
                      ! s'rc'/2Sigma_s2 at time t-1 multiplied by Lambda_3
!
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(IN)   ::  PUT,PVT,PWT ! Wind  at t
!
!   thermodynamical variables which are transformed in conservative var.
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(INOUT) ::  PTHM       ! pot. temp.
REAL, DIMENSION(KLON,1,KLEV+2,KRR), INTENT(INOUT) ::  PRM         ! mixing ratio        
!
! sources of momentum, conservative potential temperature, Turb. Kin. Energy, 
! TKE dissipation
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(INOUT) ::  PRUS,PRVS,PRWS,PRTHS,PRTKES
REAL, DIMENSION(0,0,0)        , INTENT(INOUT) ::PREPSS
! Source terms for all water kinds, PRRS(:,:,:,1) is used for the conservative
! mixing ratio
REAL, DIMENSION(KLON,1,KLEV+2,KRR), INTENT(INOUT) ::  PRRS 
! Source terms for all passive scalar variables
REAL, DIMENSION(KLON,1,KLEV+2,KSV), INTENT(INOUT) ::  PRSVS
! Sigma_s at time t+1 : square root of the variance of the deviation to the 
! saturation 
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(OUT)     ::  PSIGS
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRUS_TURB   ! evolution of rhoJ*U   by turbulence only
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRVS_TURB   ! evolution of rhoJ*V   by turbulence only 
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRTHLS_TURB ! evolution of rhoJ*thl by turbulence only
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PDRRTS_TURB  ! evolution of rhoJ*rt  by turbulence only
REAL, DIMENSION(:,:,:,:), INTENT(OUT)   ::  PDRSVS_TURB  ! evolution of rhoJ*Sv  by turbulence only
REAL, DIMENSION(:,:,:), INTENT(IN)      ::  PFLXZTHVMF 
!                                           MF contribution for vert. turb. transport 
!                                           used in the buoy. prod. of TKE
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PWTH       ! heat flux
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PWRC       ! cloud water flux
REAL, DIMENSION(:,:,:,:),INTENT(OUT) :: PWSV       ! scalar flux


!
LOGICAL , INTENT(IN)                            ::  OSUBG_COND   ! switch 
!                                                !for SUBGrid CONDensation
!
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
INTEGER :: JL, JK
!
INTEGER ::II
!
!
INTEGER       :: KMI           ! model index number 

CHARACTER(LEN=4),DIMENSION(2)  :: HLBCX, HLBCY  ! X- and Y-direc LBC

INTEGER       :: KSPLIT        ! number of time-splitting

LOGICAL       ::  OCLOSE_OUT   ! Conditional closure of 
                                                   ! the OUTPUT FM-file
LOGICAL       ::  OTURB_FLX    ! switch to write the
                               ! turbulent fluxes in the syncronous FM-file
LOGICAL       ::  OTURB_DIAG   ! switch to write some
                               ! diagnostic fields in the syncronous FM-file
LOGICAL       ::  ORMC01       ! switch for RMC01 lengths in SBL

CHARACTER*4   ::  HTURBDIM     ! dimensionality of the 
                               ! turbulence scheme
CHARACTER*4   ::  HTURBLEN     ! kind of mixing length

REAL          ::  PIMPL        ! degree of implicitness

CHARACTER(LEN=4)   ::  HFMFILE      ! Name of the output
                                    ! FM-file
CHARACTER(LEN=4)   ::  HLUOUT       ! Output-listing name for
                                    ! model n
!
REAL, DIMENSION(size(PRHODJ,1),1,size(PRHODJ,3))   :: PDXX,PDYY,PDZZ,PDZX,PDZY
                                        ! metric coefficients
REAL, DIMENSION(size(PRHODJ,1),1)     ::  PDIRCOSXW, PDIRCOSYW, PDIRCOSZW
! Director Cosinus along x, y and z directions at surface w-point
REAL, DIMENSION(size(PRHODJ,1),1)     ::  PCOSSLOPE       ! cosinus of the angle
                                 ! between i and the slope vector
REAL, DIMENSION(size(PRHODJ,1),1)     ::  PSINSLOPE       ! sinus of the angle
                                 ! between i and the slope vector

REAL,DIMENSION(KLON,1,KLEV+2)         :: ZCEI
REAL                                  :: ZCEI_MIN,ZCEI_MAX,ZCOEF_AMPL_SAT
REAL, DIMENSION(size(PSFSV,1),size(PSFSV,2),size(PSFSV,3))   :: ZSFSV
REAL, DIMENSION(:,:), ALLOCATABLE  :: ZBL_DEPTH, ZSBL_DEPTH
!
!  
!------------------------------------------------------------------------------
!
!*       1.     PRELIMINARY COMPUTATIONS
!   	        ------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_TURB_MNH',0,ZHOOK_HANDLE)
IIB=1+JPHEXT
IIE=SIZE(PZZ,1) - JPHEXT
IJB=1+JPHEXT
IJE=SIZE(PZZ,2) - JPHEXT
IKB=1+JPVEXT
IKE=SIZE(PZZ,3) - JPVEXT

!
!  
!------------------------------------------------------------------------------
!
!*       2.   INITIALISATION (CAS DU MODELE 1D)
! 
!  	      ---------------------------------   
! Numero du modele si grid nestind, toujours egal a 1
KMI=1

! Type de condition à la limite. En 1D, sans importance. A etudier en 3D.
HLBCX(1)='CYCL'
HLBCX(2)='CYCL'
HLBCY(1)='CYCL'
HLBCY(2)='CYCL'

! en dur a 1 dans MNH
KSPLIT=1

! pour ecriture et diagnostic dans mesoNH, à priori les switches toujours à .F.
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

PIMPL=1.


! tableaux qui devront etre initialisés plus en amont dans Aladin 3D s'il n'existent pas déja.

PDXX(:,:,:)=1.
PDYY(:,:,:)=1.
PDZX(:,:,:)=0.
PDZY(:,:,:)=0.

! tableau a recalculer a chaque pas de temps
! attention, PDZZ est l'altitude entre deux niveaux (et pas l'épaisseur de la couche)

DO JL = IIB,IIE
   DO JK = IKB , IKE+1
      PDZZ(JL,1,JK)=PZZF(JL,1,JK)-PZZF(JL,1,JK-1)
   ENDDO
   PDZZ(JL,1,1)=-999.
ENDDO

! tableaux qui devront etre initialisés plus en amont dans Aladin s'il
! n'existent pas déja. Dans le cas du 1D, il n'y a pas de relief,
!  ils ont donc des valeurs triviales.
PDIRCOSXW(:,:)=1.
PDIRCOSYW(:,:)=1.
PDIRCOSZW(:,:)=1.
PCOSSLOPE(:,:)=1.
PSINSLOPE(:,:)=0.

!
!  
!------------------------------------------------------------------------------
!
!
!*       3.   MULTIPLICATION PAR RHODJ 
!             POUR OBTENIR LES TERMES SOURCES DE MESONH
! 
!  	      -----------------------------------------------

!        WRITE (15,*)'PRUS debut AC_TURB_MNH=',PRUS
!        WRITE (15,*)'PRVS debut AC_TURB_MNH=',PRVS
!        WRITE (15,*)'PRWS debut AC_TURB_MNH=',PRWS
!        WRITE (15,*)'PRTHS debut AC_TURB_MNH=',PRTHS
!        WRITE (15,*)'PRRS debut AC_TURB_MNH=',PRRS
!        WRITE (15,*)'PRHODJ debut AC_TURB_MNH=',PRHODJ

PRUS(:,:,:) = PRUS(:,:,:)*PRHODJ(:,:,:)
PRVS(:,:,:) = PRVS(:,:,:)*PRHODJ(:,:,:)
PRWS(:,:,:) = PRWS(:,:,:)*PRHODJ(:,:,:) 
PRTHS(:,:,:) = PRTHS(:,:,:)*PRHODJ(:,:,:)

DO JRR=1,KRR
  PRRS(:,:,:,JRR) = PRRS(:,:,:,JRR)*PRHODJ(:,:,:)
END DO
DO JSV=1,SIZE(PRSVS,4)
  PRSVS(:,:,:,JSV) = PRSVS(:,:,:,JSV)*PRHODJ(:,:,:)
END DO

PRTKES(:,:,:)=PRTKES(:,:,:)*PRHODJ(:,:,:)

!#cjfeIF (SIZE(PREPSS,1) /= 0) PREPSS(:,:,:) = PREPSS(:,:,:)*PRHODJ(:,:,:)


!
!  
!------------------------------------------------------------------------------
!
!
!*       4.   APPEL DE LA TURBULENCE MESONH
! 
!  	      ---------------------------------   
!pour AROME, on n'utilise pas les modifs de Mireille pour la turb au bord des nuages
ZCEI_MAX=1.0
ZCEI_MIN=0.0
ZCEI=0.0
ZCOEF_AMPL_SAT=0.0
 
CALL TURB (KMI, KRR, KRRL, KRRI, HLBCX, HLBCY, KSPLIT,KMI, &
     OCLOSE_OUT,OTURB_FLX,OTURB_DIAG,OSUBG_COND,ORMC01,    &
     HTURBDIM,HTURBLEN,'NONE','NONE', HINST_SFU,PIMPL,     &
     2*PTSTEP, HFMFILE,HLUOUT,                             &
     PDXX,PDYY,PDZZ,PDZX,PDZY,PZZ,                         &
     PDIRCOSXW,PDIRCOSYW,PDIRCOSZW,PCOSSLOPE,PSINSLOPE,    &
     PRHODJ,PTHVREF,PRHODREF,                              &
     PSFTH,PSFRV,PSFSV,PSFU,PSFV,                          &
     PPABSM,PUM,PVM,PWM,PTKEM,PSVM,PSRCM,                  &
     ZBL_DEPTH,ZSBL_DEPTH,                                 &
     PUT,PVT,PWT,ZCEI,ZCEI_MIN,ZCEI_MAX,ZCOEF_AMPL_SAT,PTHM,PRM, &
     PRUS,PRVS,PRWS,PRTHS,PRRS,PRSVS,PRTKES,PSIGS,         &
     PDRUS_TURB,PDRVS_TURB,                                &
     PDRTHLS_TURB,PDRRTS_TURB,PDRSVS_TURB,                 &
     PFLXZTHVMF,PWTH,PWRC,PWSV                             )


!
!  
!------------------------------------------------------------------------------
!
!
!*       5.   DIVISION PAR RHODJ DES TERMES SOURCES DE MESONH
!             (on obtient des termes homogènes à des tendances)
! 
!  	      -----------------------------------------------

PRUS(:,:,:) = PRUS(:,:,:)/PRHODJ(:,:,:)
PRVS(:,:,:) = PRVS(:,:,:)/PRHODJ(:,:,:)
PRWS(:,:,:) = PRWS(:,:,:)/PRHODJ(:,:,:) 
PRTHS(:,:,:) = PRTHS(:,:,:)/PRHODJ(:,:,:)
PDRUS_TURB(:,:,:)=PDRUS_TURB(:,:,:)/PRHODJ(:,:,:)
PDRVS_TURB(:,:,:)=PDRVS_TURB(:,:,:)/PRHODJ(:,:,:)
PDRTHLS_TURB(:,:,:)=PDRTHLS_TURB(:,:,:)/PRHODJ(:,:,:)
PDRRTS_TURB(:,:,:)=PDRRTS_TURB(:,:,:)/PRHODJ(:,:,:)

DO JRR=1,KRR
  PRRS(:,:,:,JRR) = PRRS(:,:,:,JRR)/PRHODJ(:,:,:)
END DO
DO JSV=1,SIZE(PRSVS,4)
  PDRSVS_TURB(:,:,:,JSV) = PDRSVS_TURB(:,:,:,JSV)/PRHODJ(:,:,:) 
  PRSVS(:,:,:,JSV) = PRSVS(:,:,:,JSV)/PRHODJ(:,:,:)
END DO

PRTKES(:,:,:)=PRTKES(:,:,:)/PRHODJ(:,:,:)

!#cjfeIF (SIZE(PREPSS,1) /= 0) PREPSS(:,:,:) = PREPSS(:,:,:)/PRHODJ(:,:,:)

DEALLOCATE(ZBL_DEPTH)
DEALLOCATE(ZSBL_DEPTH)

IF (LHOOK) CALL DR_HOOK('ARO_TURB_MNH',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_TURB_MNH
