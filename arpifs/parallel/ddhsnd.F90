SUBROUTINE DDHSND(PSND,KLEN,KUNIT)

!**** *ddhsnd * - Routine to gather DDH restart data and output

!     Purpose.
!     --------
!     To gather ddh restart data and write out

!**   Interface.
!     ----------
!        *CALL* *ddhsnd *

!        Explicit arguments :
!        --------------------
!        PSND   : data to send
!        KLEN   : length of data to send
!        KUNIT  : unit to write restart data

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

INTEGER(KIND=JPIM)               :: KLEN! UNDETERMINED INTENT 
REAL(KIND=JPRB)                  :: PSND(KLEN) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KUNIT ! UNDETERMINED INTENT
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
INTEGER(KIND=JPIM) :: ILENR(NPROC)

INTEGER(KIND=JPIM) :: ILEN, ILENMAX, IRCV, &
 & IRET, ISND, ITAG, JROC  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('DDHSND',0,ZHOOK_HANDLE)
IF (LFASTRES) THEN
  IF( KLEN > 0 )THEN
    CALL PBWRITE(KUNIT,KLEN,NINTLEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - KLEN')
    ENDIF
    CALL PBWRITE(KUNIT,PSND,KLEN*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - PSND')
    ENDIF
  ENDIF

ELSE

  IF( MYPROC == 1 )THEN

    ILENMAX=KLEN
    ILENR(MYPROC)=KLEN
    DO JROC=2,NPROC
      ITAG=MTAGDDHRES+JROC*10+2
      ISND=JROC
      CALL MPL_RECV(ILENR(JROC:JROC),KSOURCE=NPRCIDS(ISND),KTAG=ITAG, &
       & CDSTRING='DDHSND:')  
      IF( ILENR(JROC) > ILENMAX )THEN
        ILENMAX=ILENR(JROC)
      ENDIF
    ENDDO

    ALLOCATE(ZBUF(1:ILENMAX))

    IF( KLEN > 0 )THEN
      CALL PBWRITE(KUNIT,KLEN,NINTLEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - KLEN')
      ENDIF
      CALL PBWRITE(KUNIT,PSND,KLEN*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - PSND')
      ENDIF
    ENDIF

    DO JROC=2,NPROC
      ITAG=MTAGDDHRES+JROC*10+3
      IRCV=JROC
      ILEN=ILENR(JROC)
      IF( ILEN > 0 )THEN
        CALL MPL_RECV(ZBUF(1:ILEN),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
         & CDSTRING='DDHSND:')  
        CALL PBWRITE(KUNIT,ILEN,NINTLEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - ILEN')
        ENDIF
        CALL PBWRITE(KUNIT,ZBUF,ILEN*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('DDHSND: PROBLEM IN PBWRITE - ZBUF')
        ENDIF
      ENDIF
  
    ENDDO

    DEALLOCATE(ZBUF)

  ELSE

    ITAG=MTAGDDHRES+MYPROC*10+2
    ISND=1
    CALL MPL_SEND(KLEN,KDEST=NPRCIDS(ISND),KTAG=ITAG, &
     & CDSTRING='DDHSND:')  

    ITAG=MTAGDDHRES+MYPROC*10+3
    ISND=1
    ILEN=KLEN
    IF( ILEN > 0 )THEN
      CALL MPL_SEND(PSND(1:ILEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
       & CDSTRING='DDHSND:')  
    ENDIF

  ENDIF

  IF( NPROC > 1 )THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(746,0)
    CALL MPL_BARRIER(CDSTRING='DDHSND:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(746,1)
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('DDHSND',1,ZHOOK_HANDLE)
END SUBROUTINE DDHSND
