MODULE BUFR_MODULE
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
    INTEGER(KIND=JPIM), parameter :: KELEM=_BUFR_JELEM
#else
    INTEGER(KIND=JPIM), parameter :: jelem=160000
    INTEGER(KIND=JPIM), parameter :: KELEM=160000
#endif
    INTEGER(KIND=JPIM), parameter :: JBUFL=5000000
    INTEGER(KIND=JPIM), parameter :: jbpw =  32
#ifdef _BUFR_JWORK
    INTEGER(KIND=JPIM), parameter :: jwork=_BUFR_JWORK
    INTEGER(KIND=JPIM), parameter :: KVALS=_BUFR_JWORK
#else
    INTEGER(KIND=JPIM), parameter :: jwork=4096000
    INTEGER(KIND=JPIM), parameter :: KVALS=4096000
#endif
    INTEGER(KIND=JPIM), parameter :: jkey=46
    INTEGER(KIND=JPIM), parameter :: jbyte=2400000

    INTEGER(KIND=JPIM), ALLOCATABLE      :: kbuff(:), kbufr(:)
    INTEGER(KIND=JPIM), dimension(jsup)  :: ksup
    INTEGER(KIND=JPIM), dimension(jsec0) :: ksec0
    INTEGER(KIND=JPIM), dimension(jsec1) :: ksec1
    INTEGER(KIND=JPIM), dimension(jsec2) :: ksec2
    INTEGER(KIND=JPIM), dimension(jsec3) :: ksec3
    INTEGER(KIND=JPIM), dimension(jsec4) :: ksec4
    INTEGER(KIND=JPIM), dimension(jkey)  :: key
    REAL(KIND=JPRB), ALLOCATABLE         :: VALUES(:), VALS(:)
    INTEGER(KIND=JPIM), ALLOCATABLE      :: ktdlst(:)
    INTEGER(KIND=JPIM), ALLOCATABLE      :: ktdexp(:)
    INTEGER(KIND=JPIM), ALLOCATABLE      :: kdata(:)
    INTEGER(KIND=JPIM)                   :: kbox

    INTEGER(KIND=JPIM)                   :: kbufl
    INTEGER(KIND=JPIM)                   :: ktdlen
    INTEGER(KIND=JPIM)                   :: ktdexl
    INTEGER(KIND=JPIM)                   :: kapp
    INTEGER(KIND=JPIM)                   :: klen
    INTEGER(KIND=JPIM), ALLOCATABLE      :: KBOXR(:)
    INTEGER(KIND=JPIM), ALLOCATABLE      :: krq(:)
    INTEGER(KIND=JPIM), ALLOCATABLE      :: kreq(:)
    INTEGER(KIND=JPIM)                   :: krql
    REAL(KIND=JPRB),    ALLOCATABLE      :: rqv(:)


    character(len= 64), ALLOCATABLE      :: cnames(:), cname(:)
    character(len= 24), ALLOCATABLE      :: cunits(:), cunit(:)
    character(len= 80), ALLOCATABLE      :: CVALS(:)
    character(len= 24), ALLOCATABLE      :: cboxu(:)
    character(len= 64), ALLOCATABLE      :: cboxn(:)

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
      endif
!     else
      if( r <= float(nvind)) then
          my_nint=nint(r)
      end if

      return
 end function my_nint
!================================
SUBROUTINE BUFR_ALLOC

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

INTEGER(KIND=JPIM) :: IRET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('BUFR_MODULE:BUFR_ALLOC',0,ZHOOK_HANDLE)

ALLOCATE(KBUFF(JBUFL),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE KBUFF')
ALLOCATE(KBUFR(JBUFL),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE KBUFR')

ALLOCATE(VALUES(KVALS),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE VALUES')
ALLOCATE(VALS(KVALS),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE VALS')
ALLOCATE(KBOXR(KVALS),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE KBOXR')
ALLOCATE(CVALS(KVALS),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE CVALS')

ALLOCATE(ktdlst(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE ktdlst')
ALLOCATE(ktdexp(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE ktdexp')
ALLOCATE(kdata(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE kdata')
ALLOCATE(krq(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE krq')
ALLOCATE(kreq(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE kreq')
ALLOCATE(rqv(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE rqv')
ALLOCATE(cnames(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cnames')
ALLOCATE(cname(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cname')
ALLOCATE(cunits(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cunits')
ALLOCATE(cunit(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cunit')
ALLOCATE(cboxu(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cboxu')
ALLOCATE(cboxn(KELEM),STAT=IRET)
IF (IRET /= 0) CALL ABOR1('BUFR_ALLOC:COULD NOT ALLOCATE cboxn')

IF (LHOOK) CALL DR_HOOK('BUFR_MODULE:BUFR_ALLOC',1,ZHOOK_HANDLE)

END SUBROUTINE BUFR_ALLOC
!==================================
END MODULE BUFR_MODULE
