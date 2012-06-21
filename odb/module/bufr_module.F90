 MODULE bufr_module
#include "tsmbkind.h"

       implicit none

!-- BUFR variable


    REAL_B   , parameter      :: rvind=1.7E38_JPRB
    INTEGER_M, parameter      :: nvind=2147483647

    INTEGER_M, parameter :: jsup =   9
    INTEGER_M, parameter :: jsec0=   3
    INTEGER_M, parameter :: jsec1=  40
    INTEGER_M, parameter :: jsec2=  64
    INTEGER_M, parameter :: jsec3=   4
    INTEGER_M, parameter :: jsec4=   2
    INTEGER_M, parameter :: jelem=80000
    INTEGER_M, parameter :: jbufl=300000
    INTEGER_M, parameter :: jbpw =  32
    INTEGER_M, parameter :: jwork=360000
    INTEGER_M, parameter :: jkey=46
    INTEGER_M, parameter :: jbyte=300000
    INTEGER_M, parameter :: kelem=80000
    INTEGER_M, parameter :: kvals=360000

    INTEGER_M, dimension(jbufl) :: kbuff, kbufr
    INTEGER_M, dimension(jsup)  :: ksup
    INTEGER_M, dimension(jsec0) :: ksec0
    INTEGER_M, dimension(jsec1) :: ksec1
    INTEGER_M, dimension(jsec2) :: ksec2
    INTEGER_M, dimension(jsec3) :: ksec3
    INTEGER_M, dimension(jsec4) :: ksec4
    INTEGER_M, dimension(jkey)  :: key
    REAL_B,    dimension(kvals) :: values, vals
    INTEGER_M, dimension(kelem) :: ktdlst
    INTEGER_M, dimension(kelem) :: ktdexp
    INTEGER_M, dimension(kelem) :: kdata
    INTEGER_M                   :: kbox

    INTEGER_M                   :: kbufl
    INTEGER_M                   :: ktdlen
    INTEGER_M                   :: ktdexl
    INTEGER_M                   :: kapp
    INTEGER_M                   :: klen
    INTEGER_M, dimension(kvals) :: kboxr


    character(len= 64), dimension(kelem) :: cnames, cname
    character(len= 24), dimension(kelem) :: cunits, cunit
    character(len= 80), dimension(kvals) :: cvals
    character(len= 24), dimension(kelem) :: cboxu
    character(len= 64), dimension(kelem) :: cboxn

 contains


       function my_nint(r)
#include "tsmbkind.h"
!
!
!**** *my_nint*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

      implicit none

      REAL_B    :: r
      INTEGER_M :: my_nint

      if( r > float(nvind)) then
          my_nint=nvind 
      else
          my_nint=nint(r)
      end if

      return
 end function my_nint

 END MODULE bufr_module
