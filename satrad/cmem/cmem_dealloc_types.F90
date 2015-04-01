!
subroutine cmem_dealloc_types (surfields)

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

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1, Only : jpim     ,jprb
USE YOMCMEMTYPES
USE YOMCMEMPAR 
!USE PARCMEM, ONLY : JPCMEMTILE, NLAY_SOIL, NOBS_ATM

  Implicit None

  type( cmem_fields ), intent (inout) :: surfields        ! active surface fields

  ! Local Arrays and Scalars:
  integer(kind=jpim) :: j
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('CMEM_DEALLOC_TYPES',0_jpim,ZHOOK_HANDLE)

  !do j = 1, nprof
  !nullify....
  !.....
  !enddo
  
       deallocate( surfields % ftair  )
       deallocate( surfields % ftveg  )
       deallocate( surfields % ftskin  )
       deallocate( surfields % ftlake  )
       deallocate( surfields % ftsurf  )
       deallocate( surfields % ftl2  )
       deallocate( surfields % ftdeep  )
       deallocate( surfields % fwc  )
       deallocate( surfields % fwc2  )
       deallocate( surfields % fwc3  )
       deallocate( surfields % ftb_soil )
       deallocate( surfields % ftb_toa )
       deallocate( surfields % fsurf_emis )
       deallocate( surfields % fsand  )
       deallocate( surfields % fclay  )
       deallocate( surfields % frho_b  )
       deallocate( surfields % fp  )
       deallocate( surfields % fWP  )
       deallocate( surfields % falpha  )
       deallocate( surfields % fteffC )
       deallocate( surfields % ftau_atm  )
       deallocate( surfields % ftb_au  )
       deallocate( surfields % ftb_ad  )
       deallocate( surfields % fsnowd  )
       deallocate( surfields % frsnow  )
       deallocate( surfields % fLSM  )
       deallocate( surfields % fTVL  )
       deallocate( surfields % fTVH  )
       deallocate( surfields % mask  )
       deallocate( surfields % ftfrac )
       deallocate( surfields % fwater  )
       deallocate( surfields % fs_laiL  )
       deallocate( surfields % fNrh_L  )
       deallocate( surfields % fNrh_H  )
       deallocate( surfields % fNrv_L  )
       deallocate( surfields % fNrv_H  )
       deallocate( surfields % ftau_veg )
       deallocate( surfields % ftth )
       deallocate( surfields % fttv )
       deallocate( surfields % fw_effL ) 
       deallocate( surfields % fw_effH )
       deallocate( surfields % fhrmodel )
       deallocate( surfields % fwc_veg )
       deallocate( surfields % fh  )
       deallocate( surfields % fb )
       deallocate( surfields % ftauN )
       deallocate( surfields % fsal_wat  )
       deallocate( surfields % ftheta  )
       deallocate( surfields % fcostheta  )
       deallocate( surfields % fsintheta  )

       deallocate( surfields % soils % tsoil )
       deallocate( surfields % soils % zsoil  )
       deallocate( surfields % soils % wcsoil  )
       deallocate( surfields % soils % eps_soil  )

       deallocate( surfields % atmos  % fZ   )
       deallocate( surfields % atmos  % fs_tatm  )
       deallocate( surfields % atmos  % fs_spres  )
       deallocate( surfields % atmos  % fs_R  )
       deallocate( surfields % atmos  % r_atm  )
       deallocate( surfields % atmos  % z_atm  )
       deallocate( surfields % atmos  % p_atm  )
       deallocate( surfields % atmos  % t_atm  )
       deallocate( surfields % atmos  % rh_atm  )
       deallocate( surfields % atmos  % ah  )
        
 
  IF (LHOOK) CALL DR_HOOK('CMEM_DEALLOC_TYPES',1_jpim,ZHOOK_HANDLE)

  Return

end subroutine cmem_dealloc_types
