MODULE bufr_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB

       implicit none

!-- BUFR variable


    REAL(KIND=JPRB)   , parameter      :: rvind=1.7E38_JPRB
    INTEGER(KIND=JPIM), parameter      :: nvind=2147483647

    INTEGER(KIND=JPIM), parameter :: jsup =   9
    INTEGER(KIND=JPIM), parameter :: jsec0=   3
    INTEGER(KIND=JPIM), parameter :: jsec1=  40
    INTEGER(KIND=JPIM), parameter :: jsec2=4096
    INTEGER(KIND=JPIM), parameter :: jsec3=   4
    INTEGER(KIND=JPIM), parameter :: jsec4=   2
#ifdef _BUFR_JELEM
    INTEGER(KIND=JPIM), parameter :: jelem=_BUFR_JELEM
    INTEGER(KIND=JPIM), parameter :: kelem=_BUFR_JELEM
#else
    INTEGER(KIND=JPIM), parameter :: jelem=160000
    INTEGER(KIND=JPIM), parameter :: kelem=160000
#endif
    INTEGER(KIND=JPIM), parameter :: jbufl=5000000
    INTEGER(KIND=JPIM), parameter :: jbpw =  32
#ifdef _BUFR_JWORK
    INTEGER(KIND=JPIM), parameter :: jwork=_BUFR_JWORK
    INTEGER(KIND=JPIM), parameter :: kvals=_BUFR_JWORK
#else
    INTEGER(KIND=JPIM), parameter :: jwork=4096000
    INTEGER(KIND=JPIM), parameter :: kvals=4096000
#endif
    INTEGER(KIND=JPIM), parameter :: jkey=46
    INTEGER(KIND=JPIM), parameter :: jbyte=2400000

    INTEGER(KIND=JPIM), dimension(jbufl) :: kbuff, kbufr
    INTEGER(KIND=JPIM), dimension(jsup)  :: ksup
    INTEGER(KIND=JPIM), dimension(jsec0) :: ksec0
    INTEGER(KIND=JPIM), dimension(jsec1) :: ksec1
    INTEGER(KIND=JPIM), dimension(jsec2) :: ksec2
    INTEGER(KIND=JPIM), dimension(jsec3) :: ksec3
    INTEGER(KIND=JPIM), dimension(jsec4) :: ksec4
    INTEGER(KIND=JPIM), dimension(jkey)  :: key
    REAL(KIND=JPRB),    dimension(kvals) :: values, vals
    INTEGER(KIND=JPIM), dimension(kelem) :: ktdlst
    INTEGER(KIND=JPIM), dimension(kelem) :: ktdexp
    INTEGER(KIND=JPIM), dimension(kelem) :: kdata
    INTEGER(KIND=JPIM)                   :: kbox

    INTEGER(KIND=JPIM)                   :: kbufl
    INTEGER(KIND=JPIM)                   :: ktdlen
    INTEGER(KIND=JPIM)                   :: ktdexl
    INTEGER(KIND=JPIM)                   :: kapp
    INTEGER(KIND=JPIM)                   :: klen
    INTEGER(KIND=JPIM), dimension(kvals) :: kboxr
    INTEGER(KIND=JPIM), dimension(kelem) :: krq
    INTEGER(KIND=JPIM), dimension(kelem) :: kreq
    INTEGER(KIND=JPIM)                   :: krql
    REAL(KIND=JPRB),    dimension(kelem) :: rqv


    character(len= 64), dimension(kelem) :: cnames, cname
    character(len= 24), dimension(kelem) :: cunits, cunit
    character(len= 80), dimension(kvals) :: cvals
    character(len= 24), dimension(kelem) :: cboxu
    character(len= 64), dimension(kelem) :: cboxn

 contains


       function my_nint(r)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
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

      REAL(KIND=JPRB)    :: r
      INTEGER(KIND=JPIM) :: my_nint

      if( r > float(nvind)) then
          my_nint=nvind 
      else
          my_nint=nint(r)
      end if

      return
 end function my_nint

END MODULE bufr_module
