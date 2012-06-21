SUBROUTINE DDHRCV(PRCV,KLEN,KUNIT)

!**** *ddhrcv * - Routine to input ddh restart data and distribute

!     Purpose.
!     --------
!     To input ddh restart data and distribute

!**   Interface.
!     ----------
!        *CALL* *ddhrcv *

!        Explicit arguments :
!        --------------------
!        PRCV   : data to send
!        KLEN   : length of data to receive
!        KUNIT  : unit to read restart data

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-08-27
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 02-06-10 by D.Dent - Additional file for GP fields
!                            LFASTRES option and improved DDH handling
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDDHRES
USE YOMCT0   , ONLY : NPROC
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOMRES   , ONLY : LFASTRES
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
REAL(KIND=JPRB)                  :: PRCV(KLEN) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KUNIT ! UNDETERMINED INTENT
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
INTEGER(KIND=JPIM) :: ILENR(NPROC)

INTEGER(KIND=JPIM) :: ILEN, ILENMAX, ILENRR, IRCV,&
 & IRET, ISND, ITAG, JROC  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('DDHRCV',0,ZHOOK_HANDLE)
IF( LFASTRES ) THEN

  IF( KLEN > 0 )THEN
    CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.1')
    ENDIF
    IF( KLEN /= ILENRR )THEN
      CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.1')
    ENDIF
    CALL PBREAD(KUNIT,PRCV,KLEN*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - PRCV')
    ENDIF
  ENDIF

ELSE

  IF( MYPROC == 1 )THEN

    ILENMAX=KLEN
    ILENR(MYPROC)=KLEN
    DO JROC=2,NPROC
      ITAG=MTAGDDHRES+JROC*10+2
      IRCV=JROC
      ILEN=1
      CALL MPL_RECV(ILENR(JROC:JROC),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
       & CDSTRING='DDHRCV:')  
      IF( ILENR(JROC) > ILENMAX )THEN
        ILENMAX=ILENR(JROC)
      ENDIF
    ENDDO

    ALLOCATE(ZBUF(1:ILENMAX))

    IF( KLEN > 0 )THEN
      CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.1')
      ENDIF
      IF( KLEN /= ILENRR )THEN
        CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.1')
      ENDIF
      CALL PBREAD(KUNIT,PRCV,KLEN*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - PRCV')
      ENDIF
    ENDIF

    DO JROC=2,NPROC
      ITAG=MTAGDDHRES+JROC*10+3
      ISND=JROC
      ILEN=ILENR(JROC)
      IF( ILEN > 0 )THEN
        CALL PBREAD(KUNIT,ILENRR,NINTLEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ILENRR.2')
        ENDIF
        IF( ILEN /= ILENRR )THEN
          CALL ABOR1('DDHRCV: WRONG LENGTH, INTERNAL ERROR.2')
        ENDIF
        CALL PBREAD(KUNIT,ZBUF,ILEN*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('DDHRCV: PROBLEM IN PBREAD - ZBUF')
        ENDIF
        CALL MPL_SEND(ZBUF(1:ILEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
         & CDSTRING='DDHRCV:')  

      ENDIF

    ENDDO

    DEALLOCATE(ZBUF)

  ELSE

    ITAG=MTAGDDHRES+MYPROC*10+2
    ISND=1
    ILENR(1)=KLEN
    CALL MPL_SEND(ILENR(1:1),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
     & CDSTRING='DDHRCV:')  

    ITAG=MTAGDDHRES+MYPROC*10+3
    IRCV=1
    ILEN=KLEN
    IF( ILEN > 0 )THEN
      CALL MPL_RECV(PRCV(1:ILEN),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
       & CDSTRING='DDHRCV:')  
    ENDIF

  ENDIF

  IF( NPROC > 1 )THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(745,0)
    CALL MPL_BARRIER(CDSTRING='DDHRCV:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(745,1)
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('DDHRCV',1,ZHOOK_HANDLE)
END SUBROUTINE DDHRCV
