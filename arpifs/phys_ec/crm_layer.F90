SUBROUTINE CRM_LAYER(KDIM, PAUX, PSURF, state_t0, state_tmp, &
 &  PGFL, FLUX, tendency_loc)


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT3   , ONLY : NSTEP
USE YOMPHY2  , ONLY : YRPHY2
USE YOMRIP   , ONLY : YRRIP
USE YOM_YGFL , ONLY : YGFL
USE YOECLDP  , ONLY : NCLDQL, NCLDQI
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE CRMDIMS  , ONLY : CRM_NX, CRM_NY, CRM_NZ, CRMVARS, RADVARS
USE CRM_INOUT, ONLY : CRM_STAT_OUT
USE YOMPHYDER  , ONLY :  STATE_TYPE, DIMENSION_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE, &
   &   FLUX_TYPE

!     ------------------------------------------------------------------
!**** *CRM_LAYER * - LAYER ROUTINE TO CALL SUPER-PARAMETRIZATION

!     PURPOSE.
!     --------
!      CALL THE CRM FROM STONY-BROOK UNIVERSITY AS AN ALTERNATIVE 
!       TO THE MOIST PHYSICS.

!     AUTHOR.
!     -------
!      ORIGINAL 06-Feb-2015   F. Vana (ECMWF)

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE) ,INTENT(IN)        :: KDIM 
TYPE (AUX_TYPE)       ,INTENT(IN)        :: PAUX
TYPE (SURF_AND_MORE_TYPE), INTENT (IN)   :: PSURF
TYPE (STATE_TYPE) ,INTENT(IN)            :: state_t0 
TYPE (STATE_TYPE) ,INTENT(IN)            :: state_tmp
REAL(KIND=JPRB)   ,INTENT(INOUT)         :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
TYPE (FLUX_TYPE)  ,INTENT(INOUT)         :: FLUX
TYPE (STATE_TYPE) ,INTENT(OUT)           :: tendency_loc


! Local variables
INTEGER(KIND=JPIM) :: J1,J2,J3,IM
type(crm_stat_out) :: zstout(KDIM%KLON)
REAL(KIND=JPRB)    :: zcrm_buffer(KDIM%KLON,crm_nx,crm_ny,KDIM%KLEV,crmvars)
REAL(KIND=JPRB)    :: zfactor_init

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CRM_LAYER',0,ZHOOK_HANDLE)

!* INITIALIZATION

!* make the first timestep longer to spinup crm if needed
IF (NSTEP == YRRIP%NSTART) THEN
  zfactor_init = 1._JPRB 
ELSE
  zfactor_init = 1._JPRB
ENDIF
zfactor_init = zfactor_init * YRPHY2%TSPHY

!*  Initialize crm's fields
IF (NSTEP == YRRIP%NSTART) THEN

  do J2=1,crm_ny
    do J1=1,crm_nx
      IM = J1+(J2-1)*crm_nx
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = &
        & state_t0%u(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = &
        & state_t0%v(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = 0._JPRB
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = &
        & state_t0%T(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = &
        & state_t0%q(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = 0._JPRB
      IM = IM + crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV:1:-1,YGFL%YCRM(IM)%MP) = 0._JPRB
    enddo
  enddo
  IM = crm_nx*crm_ny*crmvars
  PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YGFL%YCRM(IM+1:IM+radvars)%MP) = 0._JPRB
ENDIF

!-------------------------------------------------------------
!* PREPARE FOR CRM COMPUTATION AND CALL CRM

!* IFS -> CRM fields conversion
! fill-in prognostic array buffer
do J3=1,crmvars
  do J2=1,crm_ny
    do J1=1,crm_nx
      IM = J1+(J2-1)*crm_nx+(J3-1)*crm_nx*crm_ny
      zcrm_buffer(KDIM%KIDIA:KDIM%KFDIA,J1,J2,1:KDIM%KLEV,J3) = &
       & PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YGFL%YCRM(IM)%MP)
    enddo
  enddo
enddo


!* Call CRM
do J1=KDIM%KIDIA,KDIM%KFDIA
  ! For (much) better performance the NPROMA variable should be promoted making
  !    this call to be done at once. The array reshuffeling should be also
  !    avoided by using -1 loops incide the CRM.
  call crm (J1, KDIM%KLEV, state_tmp%T(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),  &
   &     state_tmp%q(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     state_tmp%cld(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1,NCLDQL), &
   &     state_tmp%cld(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1,NCLDQI), &
   &     state_tmp%a(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     state_tmp%v(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     state_tmp%u(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
 ! &     state_tmp%u(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
 ! &     state_tmp%v(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     PAUX%PAPRSF(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     PAUX%PAPRS(J1,KDIM%KLEV:KDIM%KLEV-crm_nz:-1),             &
   &     PAUX%PDELP(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),           &
   &     PAUX%PAPHIF(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1),          &
   &     PAUX%PAPHI(J1,KDIM%KLEV:KDIM%KLEV-crm_nz:-1),             &
   &     zfactor_init, zcrm_buffer(J1,:,:,:,:),                    &
   &     PSURF%PSD_VF(J1,YRSURF%YSD_VF%YLSM%MP), zstout(J1))
enddo
  

!* CRM -> IFS fields conversion
! Store prognostic arrays back in GFL buffer:
do J3=1,crmvars
  do J2=1,crm_ny
    do J1=1,crm_nx
      IM = J1+(J2-1)*crm_nx+(J3-1)*crm_nx*crm_ny
      PGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YGFL%YCRM(IM)%MP) = &
       &  zcrm_buffer(KDIM%KIDIA:KDIM%KFDIA,J1,J2,1:KDIM%KLEV,J3)
    enddo
  enddo
enddo

! Plus cloud fields for radiation 
IM = crm_nx*crm_ny*crmvars
do J1=KDIM%KIDIA,KDIM%KFDIA
  PGFL(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1,YGFL%YCRM(IM+1)%MP) = zstout(J1)%cld(1:crm_nz)
  PGFL(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1,YGFL%YCRM(IM+2)%MP) = zstout(J1)%rad_qc(1:crm_nz)
  PGFL(J1,KDIM%KLEV:KDIM%KLEV-crm_nz+1:-1,YGFL%YCRM(IM+3)%MP) = zstout(J1)%rad_qi(1:crm_nz)
enddo

! -------------------------------------------------------------------------------------
!* CONVERT CRM PRODUCTS TO IFS FLUXES AND TENDENCIES

!* Precipitations
FLUX%PFPLCL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)=(zstout(KDIM%KIDIA:KDIM%KFDIA)%precc &
 &   - zstout(KDIM%KIDIA:KDIM%KFDIA)%precsc)*1000._JPRB
FLUX%PFPLCN(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)=zstout(KDIM%KIDIA:KDIM%KFDIA)%precsc*1000._JPRB
FLUX%PFPLSL(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)=(zstout(KDIM%KIDIA:KDIM%KFDIA)%precl &
 &   - zstout(KDIM%KIDIA:KDIM%KFDIA)%precsl)*1000._JPRB
FLUX%PFPLSN(KDIM%KIDIA:KDIM%KFDIA,KDIM%KLEV)=zstout(KDIM%KIDIA:KDIM%KFDIA)%precsl*1000._JPRB
! Only convective precip for the old CLOUD scheme
PSURF%PSD_VN(KDIM%KIDIA:KDIM%KFDIA,YRSURF%YSD_VN%YACPR%MP)=zstout(KDIM%KIDIA:KDIM%KFDIA)%precc*1000._JPRB

!* Process tendencies 
DO J3=1,CRM_NZ
  J2=KDIM%KLEV-J3+1
  DO J1=KDIM%KIDIA,KDIM%KFDIA
    tendency_loc%T(J1,J2)  =  zstout(J1)%tltend(J3)
    tendency_loc%q(J1,J2)  =  zstout(J1)%qltend(J3)
    tendency_loc%cld(J1,J2,NCLDQL) =  zstout(J1)%qlltend(J3)
    tendency_loc%cld(J1,J2,NCLDQI) =  zstout(J1)%qiltend(J3)
    tendency_loc%a(J1,J2)  =  (zstout(J1)%cldl(J3) - state_tmp%a(J1,J2))/YRPHY2%TSPHY
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CRM_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CRM_LAYER
