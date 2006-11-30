SUBROUTINE DISSPEC0(KIOPROC,KSETV,KCH,KIND,KSPEC2,KFIELDS,KPOSSP,KPRTRW,PSPEC)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMCT0   , ONLY :     NPRINTLEV
USE YOMTAG   , ONLY : MTAGDISTSP
USE MPL_MODULE

#ifdef DOC

!**** *DISSPEC0*  - DISTRIBUTION OF A SET OF GLOBAL SPECTRAL FIELDS          

!     Purpose.
!     --------
!       To distribute a set of global spectral fields among processors. 
!       N.B. : all fields in the set are expected to belong to the same V-set !  

!**   Interface.
!     ----------
!        *CALL* *DISSPEC0(.....)*

!        Explicit arguments :
!        --------------------
!           - KIOPROC : I/O processor involved
!           - KSETV   : Set-V involved
!           - KCH     : chunk number
!           - KIND    : 0 -> SEND ; 1 -> RECV
!           - KSPEC2  : spectral dimension (send=>global ; recv=>local)
!           - KFIELDS : number of fields to send/receive
!           - KPOSSP  : location of first spectral coefficient for each set-W
!                       (+ 1 extra value locating the "last + 1" set-W)
!           - KPRTRW  : number of processors for set-W
!           - PSPEC   : spectral fields to send/receive

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        95-xx-xx : Original
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 99-04-21 R. El Khatib completely new purpose
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 01-07-06 by R. El Khatib : Fix on MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRTRW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSETV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOSSP(KPRTRW+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC(KSPEC2,KFIELDS) 
! ISND    : processor receiving data
! ZBUF    : communication buffer
! IBUFLEN : lenght ofcommunication buffer

INTEGER(KIND=JPIM) ::  ILEN, ISENDER, ITAG, ITAGR, JSETW, IBUFLEN, JFLD, IP, ISND
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('DISSPEC0',0,ZHOOK_HANDLE)
IF (KIND == 0) THEN

!     distribute fields to nodes

  DO JSETW=1,KPRTRW
    CALL SET2PE(ISND,0,0,JSETW,KSETV)
    ILEN = KPOSSP(JSETW+1)-KPOSSP(JSETW)
    IF ( ILEN > 0 .AND. NPRCIDS(ISND) /= MYPROC) THEN
!     There is something to send to somebody
      IBUFLEN=ILEN*KFIELDS
      ALLOCATE(ZBUF(IBUFLEN))
      IP=1
      DO JFLD=1,KFIELDS
        ZBUF(IP:IP+ILEN-1)=PSPEC(KPOSSP(JSETW):KPOSSP(JSETW)+ILEN-1,JFLD)
        IP=IP+ILEN
      ENDDO
      ITAG=MTAGDISTSP+KCH
      CALL MPL_SEND(ZBUF(1:IBUFLEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
       & CDSTRING='DISSPEC0:')  
      IF (NPRINTLEV == 2) THEN
        WRITE(NULOUT,*) 'DISSPEC0 : send spectral fields to ',&
         & NPRCIDS(ISND),' with tag ',ITAG  
      ENDIF
      DEALLOCATE(ZBUF)
    ENDIF
  ENDDO

ELSE

!     Receive fields

  IF (KSPEC2 > 0 .AND. NPRCIDS(KIOPROC) /= MYPROC) THEN
!   There is something to receive from somebody
    IBUFLEN=KSPEC2*KFIELDS
    ALLOCATE(ZBUF(IBUFLEN))
    ITAG=MTAGDISTSP+KCH
    CALL MPL_RECV(ZBUF(1:IBUFLEN),KSOURCE=NPRCIDS(KIOPROC),KTAG=ITAG, &
     & KOUNT=ILEN,KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='DISSPEC0:')  
    IF (NPRINTLEV == 2) THEN
      WRITE(NULOUT,*) 'DISSPEC0 : recv spectral field from ',ISENDER,&
       & ' with tag ',ITAGR  
    ENDIF
    IF (ILEN /= IBUFLEN) THEN
      WRITE(NULOUT,*) 'ILEN = ',ILEN,' IBUFLEN = ',IBUFLEN
      CALL ABOR1('DISSPEC0: INVALID RECEIVE MESSAGE LENGHT')
    ELSE
      IP=1
      DO JFLD=1,KFIELDS
        PSPEC(1:KSPEC2,JFLD)=ZBUF(IP:IP+KSPEC2-1)
        IP=IP+KSPEC2
      ENDDO
    ENDIF
    DEALLOCATE(ZBUF)
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('DISSPEC0',1,ZHOOK_HANDLE)
END SUBROUTINE DISSPEC0
