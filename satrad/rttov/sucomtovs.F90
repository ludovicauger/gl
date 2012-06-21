!+ Initialize global variables
!
SUBROUTINE SUCOMTOVS
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

! Description:
!   
!
! Method:
!   
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
! 1         01/05/2000  Original code.
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jptovs ,&     ! Max no. of sats in coef file
  jpdmsp ,&     ! Max no. of sats in coef file
  jpmet  ,&     ! Max no. of sats in coef file
  jpgoes ,&     ! Max no. of sats in coef file
  jpgms  ,&     ! Max no. of sats in coef file
  jpnsat ,&     ! Total max sats to be used
  jplev  ,&     ! No. of pressure levels
  jpnav  ,&     ! No. of profile variables
  jpnsav ,&     ! No. of surface air variables
  jpnssv ,&     ! No. of skin variables
  jpncv  ,&     ! No. of cloud variables
  jppf   ,&     ! Max no. profiles
  jpch   ,&     ! Max. no. of tovs channels
  jphir  ,&     ! Max. no. of hirs channels
  jpmsu  ,&     ! Max. no. of msu channels
  jpssu  ,&     ! Max. no. of ssu channels
  jpchus ,&     ! Max. no. of channels used tovs
  jpchpf ,&     ! Max no. of profs * chans used
  jpcofm ,&     ! Mixed gas coeffs (max)
  jpcofw ,&     ! Water vapour coeffs (max)
  jpcofo ,&     ! Ozone coeffs (max)
  jpst   ,&     ! Max no. of surface types
  iu1    ,&     ! Unit for rt files
  jmwcldtop     ! Upper level for lwp calcs
  
  USE CPARAM , ONLY : &
  ! Imported Scalar Variables with intent (in):
  njptovs  ,&   ! no. of sats in coef file
  njpdmsp  ,&   ! no. of sats in coef file
  njpmet   ,&   ! no. of sats in coef file
  njpgoes  ,&   ! no. of sats in coef file
  njpgms   ,&   ! no. of sats in coef file
  njpnsat  ,&   ! Total max sats to be used
  njplev   ,&   ! No. of pressure levels
  njpnav   ,&   ! No. of profile variables
  njpnsav  ,&   ! No. of surface air variables
  njpnssv  ,&   ! No. of skin variables
  njpncv   ,&   ! No. of cloud variables
  njppf    ,&   ! Max no. profiles
  njpch    ,&   ! Max. no. of tovs channels 
  njphir   ,&   ! Max. no. of hirs channels
  njpmsu   ,&   ! Max. no. of msu channels
  njpssu   ,&   ! Max. no. of ssu channels
  njpchus  ,&   ! Max. no. of channels used tovs
  njpchpf  ,&   ! Max no. of profs * chans used
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo  ,&   ! Ozone coeffs (max)
  njpst    ,&   ! Max no. of surface types
  niu1     ,&   ! Unit for rt files 
  nmwcldtop     ! Upper level for lwp calcs
  
  IMPLICIT NONE
!- End of header ------------------------------------------------------
  !
  njptovs = jptovs
  njpdmsp = jpdmsp
  njpmet  = jpmet
  njpgoes = jpgoes
  njpgms  = jpgms
  njpnsat = jpnsat
  njplev  = jplev
  njpnav  = jpnav
  njpnsav = jpnsav
  njpnssv = jpnssv
  njpncv  = jpncv
  njppf   = jppf
  njpch   = jpch
  njphir  = jphir
  njpmsu  = jpmsu
  njpssu  = jpssu
  njpchus = jpchus
  njpchpf = jpchpf
  njpcofm = jpcofm
  njpcofw = jpcofw
  njpcofo = jpcofo
  njpst   = jpst
  niu1    = iu1
  nmwcldtop = jmwcldtop

  RETURN
END SUBROUTINE SUCOMTOVS
