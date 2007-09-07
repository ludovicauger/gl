! Module used for data plotting 
!-------------------------------------------------------------------------------

MODULE mod_sat_plot

!-------------------------------------------------------------------------------
!
! Description:
!    The module contains subroutines used in programs that plot the data. 
!
!    Subroutines :  set_max, set_range, set_interval
!    
! Author : Jonathan Smith sts@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20030701   Jonathan Smith 
!
! Code Description:
! Language: Fortran 90.
! Software Standards: "European Standards for Writing and Documenting Exchangeable Fortran 90 Code".
!===============================================================================
!
! Declarations:

!-------------------------------------------------------------------------------
! Local declarations     ( variables needed by several module procedures )
!===============================================================================

IMPLICIT NONE

! Subroutines
!--------------
CONTAINS

SUBROUTINE set_max( data_max, plot_max )
!-------------------------------------------------------------------------------
!
! Description:
!   Set a plot maximum given the data max. 
!
! Author : Jonathan Smith 
!
! History:
! Version      Date       Name
! ----------   ---------- ----
! Initial      20030701   Jonathan Smith 
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
 
REAL, INTENT(IN) :: data_max 

REAL, INTENT(OUT) :: plot_max 

REAL :: data_log,     & ! holds log of data_max
       tens,          & ! power of ten required
       frac             ! fractional part 
!Begin set_max subroutine
  data_log = log10( data_max) 
  tens = INT( data_log ) 
  frac = 10 ** (data_log - tens) 
! if ( frac > 7.5 ) then 
!   frac = 10.0  
! else 
!   if ( frac > 5.0 ) then 
!     frac = 7.5  
!   else 
!     if ( frac > 2.5 ) then 
!       frac = 5.0  
!     else 
!       if ( frac > 2.0 ) then 
!         frac = 2.5  
!       else
!         frac = 2.0   
!       end if     
!     end if     
!   end if     
! end if     
  if ( frac < 1.2 ) then 
    frac = 1.2 
  else 
    frac = ceiling( frac )
  end if
  plot_max = frac * ( 10 ** tens)  
 
  return 
 
!-------------------------------------------------------------------------------
END SUBROUTINE set_max

SUBROUTINE set_min( data_min, plot_min )
!-------------------------------------------------------------------------------
!
! Description:
!   Set a plot minimum given the data min. 
!
! Author : Jonathan Smith 
!
! History:
! Version      Date       Name
! ----------   ---------- ----
! Initial      20030701   Jonathan Smith 
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
 
REAL, INTENT(IN) :: data_min 

REAL, INTENT(OUT) :: plot_min 

REAL :: data_log,     & ! holds log of data_max
       tens,          & ! power of ten required
       frac             ! fractional part 
!Begin set_min subroutine
  data_log = log10( data_min) 
  tens = INT( data_log ) 
  frac = 10 ** (data_log - tens) 
!  if ( frac < 2.0 ) then 
!    frac = 1.0   
!  else 
!    if ( frac < 2.5 ) then 
!      frac = 2.0  
!    else 
!     if ( frac < 5.0 ) then 
!       frac = 2.5  
!     else 
!       if ( frac < 7.5 ) then 
!         frac = 5.0  
!       else
!         frac = 7.5      
!       end if     
!     end if     
!   end if     
! end if     
  frac = floor( frac )
  plot_min = frac * ( 10 ** tens)  
 
  return 
 
!-------------------------------------------------------------------------------
END SUBROUTINE set_min


SUBROUTINE set_range( data_max, data_min, plot_max, plot_min, margin)  
!-------------------------------------------------------------------------------
!
! Description:
!   Set a plot maximum and minima given the data range. 
!
! Author : Jonathan Smith 
!
! History:
! Version      Date       Name
! ----------   ---------- ----
! Initial      20030701   Jonathan Smith 
!===============================================================================

IMPLICIT NONE

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
 
REAL, INTENT(IN) :: data_max, data_min 
INTEGER, INTENT(IN) ::  margin         ! optional margin around max & min (set to -1 to ignore)

REAL, INTENT(OUT) :: plot_max, plot_min 

REAL :: ratio,        & ! ratio of max to min 
        data_min_l      ! local data_min 
REAL, PARAMETER :: invert = -1.0 

!Begin set_range subroutine
            
! first check if there is no range
  no_range : if (data_max == data_min) then
    plot_max = data_max * 1.01
    plot_min = data_min * 0.99
  else 
    use_margin : if (margin /= -1) then
      plot_max = margin *  ceiling( data_max / margin ) 
      plot_min = margin *    floor( data_min / margin ) 
    else 
      ! set max 
      call set_max(data_max, plot_max)
    
      !check if minimum is negative
      negative : if ( plot_min < 0.0 ) then
        data_min_l = data_min * invert
        call set_max(data_min_l, plot_min) 
        ratio = plot_max / plot_min 
        ! set equal if nearly the same magnitude
        near_equal : if (( ratio > 0.8 ) .and. (ratio < 1.0)) then
          plot_min = invert * plot_max
        else 
          if (( ratio < 1.2) .and. ( ratio > 1.0)) then 
            plot_max = plot_min
            plot_min = invert * plot_min
          else 
            plot_min = invert * plot_min
          end if
        end if near_equal
      else
      ! set min 
        call set_min(data_min, plot_min)
        ratio = plot_min / plot_max
        if ( ratio < 0.2 ) then 
          plot_min = 0.0
        end if
      end if negative
    end if use_margin
  end if no_range  
  print *, '>>> set range ', data_max, data_min, plot_max, plot_min                       
  return 
 
!-------------------------------------------------------------------------------
END SUBROUTINE set_range
 
! End of module
!-------------------------------------------------------------------------------
END MODULE mod_sat_plot

