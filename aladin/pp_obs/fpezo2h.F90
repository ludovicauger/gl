SUBROUTINE FPEZO2H(CDCONF)

#include "tsmbkind.h"

USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA
USE YOMFPEZO , ONLY : NFPEBLKS
USE YOMDFPB  , ONLY : NELENHFP ,HEFPBUF  ,NESTAHFP
USE YOMPFPB  , ONLY : NELENGFP ,GEFPBUF  ,NESTAGFP

#ifdef DOC

!**** *FPEZO2H: Post-processing of extension zone

!     Purpose.
!     --------

!          Control subroutine for post-processing of extension zone :
!          Fill a buffer with fields to biperiodicise
!          then biperiodicise, then finally apply a correction to control
!          the non-physical overshoots of biperiodicisation.

!**   Interface.
!     ----------
!        *CALL* *FPEZO2H(CDCONF)*

!     Explicit arguments :
!     --------------------
!        CDCONF - Configuration of work :
!                 'A' : dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      SUFPSC2B, FPEZONE, EPOS, ENDEPOS, SUEFPBIP.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        G. Radnoti

!     Modifications.
!     --------------
!        Original : 98-09-29
!                   00-11-03 R. Randriamampianina remove all *IO*... 
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvments
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER(LEN=1), INTENT(IN) :: CDCONF


REAL_B, ALLOCATABLE :: ZBUF(:)       ! biperiodicisation buffer

INTEGER_M :: ILENBUF                 ! lenghth of biperiodicisation buffer
INTEGER_M :: JBLOC                   ! Working block index
INTEGER_M, ALLOCATABLE :: ISTABUF(:) ! start adress of block in buffer

LOGICAL :: LLBIP(NFPBFOUT)           ! .T. if biperiodicisation must be performed

!     ------------------------------------------------------------------


!        1.   Allocate and setup input buffer

ALLOCATE(ISTABUF(NFPBLOCS))
CALL SUFPSC2B(NFPBFOUT,ISTABUF,ILENBUF,NFPROMA,NFPBLOCS)
ALLOCATE(ZBUF(ILENBUF))

!        2.   Fill input buffer

DO JBLOC=1,NFPBLOCS
  CALL EPOS(JBLOC,CDCONF,ZBUF,ILENBUF,ISTABUF(JBLOC))
ENDDO


!        3.   Biperiodicize fields

! Notice : LLBIP is used to save cpu time. Its usefulness is not sure !
SELECT CASE (CDCONF)
  CASE ('A')
    LLBIP(:)=.TRUE.
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,HEFPBUF,NELENHFP,NESTAHFP)
  CASE ('G')
    CALL SUEFPBIP(.FALSE.,LLBIP)
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,GEFPBUF,NELENGFP,NESTAGFP)
  CASE  ('P')
    CALL SUEFPBIP(.TRUE.,LLBIP)
    CALL FPEZONE(LLBIP,ZBUF,ILENBUF,ISTABUF,HEFPBUF,NELENHFP,NESTAHFP)
  CASE DEFAULT
    CALL ABOR1('FPEZO2H : UNKNOWN CONFIGURATION')
END SELECT


!        4.   Deallocate input buffer

DEALLOCATE(ZBUF)
DEALLOCATE(ISTABUF)


!        5;   Corrections on biperiodicized fields

DO JBLOC=1,NFPEBLKS
  CALL ENDEPOS(JBLOC,CDCONF)
ENDDO


RETURN
END SUBROUTINE FPEZO2H
