!
subroutine cmem_alloc_types (nprof,surfields)

  ! Description:
  ! allocation of CMEM variables structure
  !
  ! Method:
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !
  ! Code Description:
  !   Language:           Fortran 90.
  ! Modules used:
  ! Imported Parameters:
  !
  ! Author: Joaquin Munoz Sabater  Feb-10
  !
  ! Modifications:  J. Munoz Sabater  Sep-12 --> included angular fields
  !                 J. Munoz Sabater  Nov-14 --> included lake temp and numbering corrected


USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1, Only : jpim     ,jprb
USE YOMCMEMTYPES 
USE YOMCMEMPAR

  Implicit None

  integer(kind=jpim), intent(in)      :: nprof            ! number of grid-points per thread
  type( cmem_fields ), intent (inout) :: surfields        ! active surface fields

  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 100
  Integer(Kind=jpim) :: alloc_status(n_ios)
  integer(kind=jpim) :: j, err
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  logical, save :: first_entry = .true.

#include "abor_cmem.h"


  IF (LHOOK) CALL DR_HOOK('CMEM_ALLOC_TYPES',0_jpim,ZHOOK_HANDLE)

 if (first_entry) then
       ! general fields
       nullify( surfields % ftair )
       nullify( surfields % ftveg )
       nullify( surfields % ftskin )
       nullify( surfields % ftlake )
       nullify( surfields % ftsurf )
       nullify( surfields % ftl2 )
       nullify( surfields % ftdeep )
       nullify( surfields % fwc )
       nullify( surfields % fwc2 )
       nullify( surfields % fwc3 )
       nullify( surfields % ftb_soil)
       nullify( surfields % ftb_toa)
       nullify( surfields % fsurf_emis)
       nullify( surfields % fsand )
       nullify( surfields % fclay )
       nullify( surfields % frho_b )
       nullify( surfields % fp )
       nullify( surfields % fWP )
       nullify( surfields % falpha )
       nullify( surfields % fteffC)
       nullify( surfields % ftau_atm )
       nullify( surfields % ftb_au )
       nullify( surfields % ftb_ad )
       nullify( surfields % fsnowd )
       nullify( surfields % frsnow )
       nullify( surfields % fLSM )
       nullify( surfields % fTVL )
       nullify( surfields % fTVH )
       nullify( surfields % mask )
       nullify( surfields % ftfrac)
       nullify( surfields % fwater )
       nullify( surfields % fs_laiL )
       nullify( surfields % fNrh_L )
       nullify( surfields % fNrh_H )
       nullify( surfields % fNrv_L )
       nullify( surfields % fNrv_H )
       nullify( surfields % ftau_veg)
       nullify( surfields % ftth)
       nullify( surfields % fttv)
       nullify( surfields % fw_effL) 
       nullify( surfields % fw_effH)
       nullify( surfields % fhrmodel)
       nullify( surfields % fwc_veg)
       nullify( surfields % fh )
       nullify( surfields % fb)
       nullify( surfields % ftauN)
       nullify( surfields % fsal_wat )
       nullify( surfields % ftheta )
       nullify( surfields % fcostheta )
       nullify( surfields % fsintheta )
       ! atmosphere
       nullify( surfields % atmos  % fZ  )
       nullify( surfields % atmos  % fs_tatm )
       nullify( surfields % atmos  % fs_spres )
       nullify( surfields % atmos  % fs_R )
       nullify( surfields % atmos  % r_atm )
       nullify( surfields % atmos  % z_atm )
       nullify( surfields % atmos  % p_atm )
       nullify( surfields % atmos  % t_atm )
       nullify( surfields % atmos  % rh_atm )
       nullify( surfields % atmos  % ah )
       !
    first_entry = .false.
 endif

 ! Initialize allocation status variable
 alloc_status(:)=-1_JPIM
   if (.not. associated( surfields % ftair ))      allocate( surfields % ftair (nprof), STAT=alloc_status(1) )
   if (.not. associated( surfields % ftveg ))      allocate( surfields % ftveg (nprof), STAT=alloc_status(2) )
   if (.not. associated( surfields % ftskin ))     allocate( surfields % ftskin (nprof), STAT=alloc_status(3) )
   if (.not. associated( surfields % ftlake ))     allocate( surfields % ftlake (nprof), STAT=alloc_status(4) )
   if (.not. associated( surfields % ftsurf ))     allocate( surfields % ftsurf (nprof), STAT=alloc_status(5) )
   if (.not. associated( surfields % ftl2 ))       allocate( surfields % ftl2 (nprof), STAT=alloc_status(6) )
   if (.not. associated( surfields % ftdeep ))     allocate( surfields % ftdeep (nprof), STAT=alloc_status(7) )
   if (.not. associated( surfields % fwc ))        allocate( surfields % fwc (nprof), STAT=alloc_status(8) )
   if (.not. associated( surfields % fwc2 ))       allocate( surfields % fwc2 (nprof), STAT=alloc_status(9) )
   if (.not. associated( surfields % fwc3 ))       allocate( surfields % fwc3 (nprof), STAT=alloc_status(10) )
   if (.not. associated( surfields % ftb_soil ))   allocate( surfields % ftb_soil(nprof,2), STAT=alloc_status(11) )
   if (.not. associated( surfields % ftb_toa ))    allocate( surfields % ftb_toa(nprof,2), STAT=alloc_status(12) )
   if (.not. associated( surfields % fsurf_emis )) allocate( surfields % fsurf_emis(nprof,2), STAT=alloc_status(13) )
   if (.not. associated( surfields % fsand ))       allocate( surfields % fsand (nprof), STAT=alloc_status(14) )
   if (.not. associated( surfields % fclay ))      allocate( surfields % fclay (nprof), STAT=alloc_status(15) )
   if (.not. associated( surfields % frho_b ))     allocate( surfields % frho_b (nprof), STAT=alloc_status(16) )
   if (.not. associated( surfields % fp ))         allocate( surfields % fp (nprof), STAT=alloc_status(17) )
   if (.not. associated( surfields % fWP ))        allocate( surfields % fWP (nprof), STAT=alloc_status(18) )
   if (.not. associated( surfields % falpha ))     allocate( surfields % falpha (nprof), STAT=alloc_status(19) )
   if (.not. associated( surfields % fteffC ))      allocate( surfields % fteffC(nprof,2), STAT=alloc_status(20) )
   if (.not. associated( surfields % ftau_atm ))   allocate( surfields % ftau_atm (nprof), STAT=alloc_status(21) )
   if (.not. associated( surfields % ftb_au ))     allocate( surfields % ftb_au (nprof), STAT=alloc_status(22) )
   if (.not. associated( surfields % ftb_ad ))     allocate( surfields % ftb_ad (nprof), STAT=alloc_status(23) )
   if (.not. associated( surfields % fsnowd ))     allocate( surfields % fsnowd (nprof), STAT=alloc_status(24) )
   if (.not. associated( surfields % frsnow ))     allocate( surfields % frsnow (nprof), STAT=alloc_status(25) )
   if (.not. associated( surfields % fLSM ))       allocate( surfields % fLSM (nprof), STAT=alloc_status(26) )
   if (.not. associated( surfields % fTVL ))       allocate( surfields % fTVL (nprof), STAT=alloc_status(27) )
   if (.not. associated( surfields % fTVH ))       allocate( surfields % fTVH (nprof), STAT=alloc_status(28) )
   if (.not. associated( surfields % mask ))       allocate( surfields % mask (nprof), STAT=alloc_status(29) )
   if (.not. associated( surfields % ftfrac ))     allocate( surfields % ftfrac(nprof,JPCMEMTILE), STAT=alloc_status(30) )
   if (.not. associated( surfields % fwater ))     allocate( surfields % fwater (nprof), STAT=alloc_status(31) )
   if (.not. associated( surfields % fs_laiL ))    allocate( surfields % fs_laiL (nprof), STAT=alloc_status(32) )
   if (.not. associated( surfields % fNrh_L ))     allocate( surfields % fNrh_L (nprof), STAT=alloc_status(33) )
   if (.not. associated( surfields % fNrh_H ))     allocate( surfields % fNrh_H (nprof), STAT=alloc_status(34) )
   if (.not. associated( surfields % fNrv_L ))     allocate( surfields % fNrv_L (nprof), STAT=alloc_status(35) )
   if (.not. associated( surfields % fNrv_H ))     allocate( surfields % fNrv_H (nprof), STAT=alloc_status(36) )
   if (.not. associated( surfields % ftau_veg ))   allocate( surfields % ftau_veg(nprof,2) , STAT=alloc_status(37))
   if (.not. associated( surfields % ftth ))       allocate( surfields % ftth(nprof,2), STAT=alloc_status(38) )
   if (.not. associated( surfields % fttv ))       allocate( surfields % fttv(nprof,2), STAT=alloc_status(39) )
   if (.not. associated( surfields % fw_effL ))    allocate( surfields % fw_effL(nprof,2), STAT=alloc_status(40) ) 
   if (.not. associated( surfields % fw_effH ))    allocate( surfields % fw_effH(nprof,2), STAT=alloc_status(41) )
   if (.not. associated( surfields % fhrmodel ))   allocate( surfields % fhrmodel(nprof,2), STAT=alloc_status(42) )
   if (.not. associated( surfields % fwc_veg ))    allocate( surfields % fwc_veg(nprof,2), STAT=alloc_status(43) )
   if (.not. associated( surfields % fh ))         allocate( surfields % fh (nprof), STAT=alloc_status(44) )
   if (.not. associated( surfields % fb ))         allocate( surfields % fb(nprof,2), STAT=alloc_status(45))
   if (.not. associated( surfields % ftauN ))      allocate( surfields % ftauN(nprof,2), STAT=alloc_status(46) )
   if (.not. associated( surfields % fsal_wat ))   allocate( surfields % fsal_wat (nprof), STAT=alloc_status(47))

!       allocate( surfields % soils % tsoil(nlay_soil) )
!       allocate( surfields % soils % zsoil (nlay_soil) )
!       allocate( surfields % soils % wcsoil (nlay_soil) )
!       allocate( surfields % soils % eps_soil (nlay_soil) )
   if (.not. associated( surfields % atmos % fZ ))      allocate( surfields % atmos  % fZ  (nprof), STAT=alloc_status(48) )
!  if (.not. associated( surfields % atmos % fs_tatm )) allocate( surfields % atmos  % fs_tatm (nprof,nobs_atm) )
   if (.not. associated( surfields % atmos % fs_spres )) allocate( surfields % atmos  % fs_spres (nprof), STAT=alloc_status(49) )
!   if (.not. associated( surfields % atmos  % fs_R )) allocate( surfields % atmos  % fs_R (nprof,nobs_atm) )
   if (.not. associated( surfields % atmos % r_atm ))  allocate( surfields % atmos  % r_atm (nprof), STAT=alloc_status(50) )
   if (.not. associated( surfields % atmos % z_atm ))  allocate( surfields % atmos  % z_atm (nprof), STAT=alloc_status(51) )
   if (.not. associated( surfields % atmos % p_atm ))  allocate( surfields % atmos  % p_atm (nprof), STAT=alloc_status(52) )
   if (.not. associated( surfields % atmos % t_atm ))  allocate( surfields % atmos  % t_atm (nprof), STAT=alloc_status(53) )
   if (.not. associated( surfields % atmos % rh_atm )) allocate( surfields % atmos  % rh_atm (nprof), STAT=alloc_status(54) )
   if (.not. associated( surfields % atmos % ah ))     allocate( surfields % atmos  % ah (nprof), STAT=alloc_status(55) )
   if (.not. associated( surfields % ftheta ))   allocate( surfields % ftheta (nprof), STAT=alloc_status(56))
   if (.not. associated( surfields % fcostheta ))   allocate( surfields % fcostheta (nprof), STAT=alloc_status(57))
   if (.not. associated( surfields % fsintheta ))   allocate( surfields % fsintheta (nprof), STAT=alloc_status(58))

        
   If( any(alloc_status(1:58) /= 0) ) then
      WRITE(0,*) 'PROBLEM ALLOCATING CMEM VARIABLES ***********'
      CALL ABOR_CMEM('------ Memory allocation error in CMEM -------') 
      Return
   End If

  IF (LHOOK) CALL DR_HOOK('CMEM_ALLOC_TYPES',1_jpim,ZHOOK_HANDLE)

  Return

end subroutine cmem_alloc_types
