subroutine rttov_distribute_hydro( ncol, icol, nlev, cwc, cic, cc, rain, sp, &
 & crain, csp, convection_fraction, cld_profile)
! AJGDB need consistent naming convention in inputs to this routine and through RTTOV?
!
! Distribute cloud and precipitation into independent columns with the aproach
! used as part of the optimal scheme of O'Dell et al. (2007, JAS) with:
!
!   a) maximum cloud overlap.
!   b) large-scale precipitation is created only in cloudy columns, and "falls out"
!   c) convective precipitation confined according to a separate fraction
!
! This function is intended to be called once for each independent column that is required:  
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!   1.0    10/2012   Initial version     (A Geer)
!

Use parkind1, only: jpim, jprb
Use rttov_types, only : rttov_profile_cloud 
!INTF_OFF
USE YOMHOOK, ONLY: LHOOK , DR_HOOK
!INTF_ON

IMPLICIT NONE

integer(kind=jpim), intent(in) :: ncol ! Total number of independent columns
integer(kind=jpim), intent(in) :: icol ! Index of the independent column to be generated [1-ncol]
integer(kind=jpim), intent(in) :: nlev ! Number of vertical levels
real(kind=jprb),    intent(in) :: cwc(nlev)  ! Cloud water content [kg/kg]
real(kind=jprb),    intent(in) :: cic(nlev)  ! Cloud ice content   [kg/kg]
real(kind=jprb),    intent(in) :: cc(nlev)   ! Cloud cover         [0-1]
real(kind=jprb),    intent(in) :: rain(nlev) ! Rain water content (large-scale) [kg/kg]
real(kind=jprb),    intent(in) :: sp(nlev)   ! Snow water content (large-scale) [kg/kg]
real(kind=jprb),    intent(in) :: crain(nlev)! Rain water content (convective)  [kg/kg]
real(kind=jprb),    intent(in) :: csp(nlev)  ! Snow water content (convective)  [kg/kg]
real(kind=jprb),    intent(in) :: convection_fraction ! Convective precipitation fraction [0-1]
type (rttov_profile_cloud), intent(out) :: cld_profile

!INTF_END

logical            :: lhydro_present
integer(kind=jpim) :: ilev, ncloudycol(nlev), nconvcol
real(kind=jprb)    :: scale_to_column, new_precip, liquid_fraction
real(kind=jprb)    :: profile_precip(nlev), column_precip(nlev)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_HYDRO',0_jpim,ZHOOK_HANDLE)        

lhydro_present = .false.

! Distribute cloud according to maximum overlap 
do ilev=1,nlev
  ncloudycol(ilev) = nint(cc(ilev) * ncol)
  if (icol <= ncloudycol(ilev)) then
    lhydro_present = .true.
    scale_to_column = real(ncol,JPRB)/ncloudycol(ilev)
    cld_profile % cc(ilev)  = 1.0_JPRB   
    cld_profile % clw(ilev) = cwc(ilev) * scale_to_column   
    cld_profile % ciw(ilev) = cic(ilev) * scale_to_column      
  else
    cld_profile % cc(ilev)  = 0.0_JPRB  
    cld_profile % clw(ilev) = 0.0_JPRB    
    cld_profile % ciw(ilev) = 0.0_JPRB    
  endif
enddo

! Distribute large scale precipitation
!  - add precipitation where there is cloud
!  - allow it to fall into clear air
profile_precip(:) = rain(:) + sp(:)
column_precip(1) = 0.0_JPRB
cld_profile % rain(1) = 0.0_JPRB
cld_profile % sp  (1) = 0.0_JPRB
do ilev=2,nlev
  if (profile_precip(ilev) > 0.0_JPRB) then

    new_precip = profile_precip(ilev) - profile_precip(ilev-1)
    if (new_precip > 0.0) then 

      ! Keep "old" precip in same positions
      column_precip(ilev) = column_precip(ilev-1)

      ! Add new precip where there is cloud
      if(icol <= ncloudycol(ilev)) then 
        scale_to_column = real(ncol,JPRB)/ncloudycol(ilev)
        column_precip(ilev) = column_precip(ilev) + new_precip * scale_to_column
      endif 

    else 

      ! Keep precip in the same positions as layer above
      ! but rescale it to get the correct amount.
      column_precip(ilev) = &
        & column_precip(ilev-1) * profile_precip(ilev) / profile_precip(ilev-1)

    endif

    ! Partition into liquid and ice
    lhydro_present = .true.
    liquid_fraction = rain(ilev) / profile_precip(ilev)
    cld_profile % rain(ilev) = liquid_fraction * column_precip(ilev)
    cld_profile % sp  (ilev) = (1.0_JPRB - liquid_fraction) * column_precip(ilev)

  else

    column_precip(ilev)      = 0.0_JPRB
    cld_profile % rain(ilev) = 0.0_JPRB
    cld_profile % sp  (ilev) = 0.0_JPRB

  endif
enddo

! Convective precip
nconvcol = nint(convection_fraction * ncol)
if( icol <= nconvcol ) then
  lhydro_present = .true.
  scale_to_column = real(ncol,JPRB)/nconvcol
  do ilev=1,nlev
    cld_profile % rain(ilev) = cld_profile % rain(ilev) + crain(ilev) * scale_to_column
    cld_profile % sp  (ilev) = cld_profile % sp  (ilev) + csp  (ilev) * scale_to_column
  enddo
endif

! An independent column must be purely cloudy or purely clear 
if (lhydro_present) then
  cld_profile % cfrac = 1.0_JPRB
else
  cld_profile % cfrac = 0.0_JPRB
endif

IF (LHOOK) CALL DR_HOOK('RTTOV_DISTRIBUTE_HYDRO',1_jpim,ZHOOK_HANDLE)        

end subroutine rttov_distribute_hydro
