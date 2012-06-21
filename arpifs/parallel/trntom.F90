SUBROUTINE TRNTOM(KSEFRE,KNCMAX,KFLDSUR,PTAB)

!-----------------------------------------------------------------------
!       Transposition of the buffer in the sense horizontal to vertical
!       Called by the subroutine trageo

!     Author:
!     ------
!       Bouchaib Radi

!     Modifications.
!     --------------
!       Nettoyage et passage en MPE par V. SARAVANE : OCTOBRE 1995
!       Ajout de ksefre , J. F. Estrade : novembre 95
!       Doctorizing , M.Hamrud,L.Isaksen :February 96
!       M.Hamrud   : 00-02-02  Removal of MYSENDA etc.
!------------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NPROCM, MYSETV, MYSETW
USE YOMCT0   , ONLY : NPRTRW
USE YOMMPI   , ONLY : MREALT
USE YOMLAP   , ONLY : NACM0
USE YOMTAG   , ONLY : MTAGNM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDSUR
INTEGER_M :: KNCMAX
INTEGER_M :: KSEFRE



REAL_B :: PTAB(KFLDSUR,KSEFRE)
REAL_B :: ZBUF(KFLDSUR+KSEFRE)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, ILRECV, IPOS, IRECD, IRECV,&
             &ISEND, ISP, ITAG, JFL, JJPROC, JM, JN,IRECVSETA,ISENDSETA

!    INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET

!     ------------------------------------------------------------------

IBFLEN = KFLDSUR+KSEFRE

DO JJPROC=1,NPRTRW-1

  ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JJPROC)
  CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)

! Transpose data used on local processor

  IPOS = 0
  DO JN=0,KNCMAX
    IF (NPROCM(JN)  ==  MYPROC) THEN
      DO JM=0,JN
        IF (NPROCM(JM)  ==  ISEND) THEN
          IF (JM  ==  0) THEN
            DO JFL=1,KFLDSUR
              IPOS = IPOS+1
              ZBUF(IPOS) = PTAB(JFL,NACM0(0)+JN*2)
            ENDDO
          ELSE
            DO JFL=1,KFLDSUR
              ISP = NACM0(JM)+(JN-JM)*2
              IPOS = IPOS+1
              ZBUF(IPOS) = PTAB(JFL,ISP)
              IPOS = IPOS + 1
              ZBUF(IPOS) = PTAB(JFL,ISP+1)
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO

! Send message (if not empty)

  IF (IPOS > 0) THEN
    IF (IPOS > IBFLEN) CALL ABOR1(' TRNTOM : MESSAGE LONGER THAN IBFLEN')
    CALL MPE_SEND(ZBUF,IPOS,MREALT,NPRCIDS(ISEND),MTAGNM,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' TRNTOM : ERROR IN MPE_SEND')
  ENDIF

! Receive message (if not empty)

  IRECVSETA=MYRECVSET(NPRTRW,MYSETW,JJPROC)
  CALL SET2PE(IRECV,0,0,IRECVSETA,MYSETV)
  CALL MPE_RECV(ZBUF,IBFLEN,MREALT,NPRCIDS(IRECV),MTAGNM,0,0,0,&
   &ILRECV,IRECD,ITAG,IERR)
  IF (IERR < 0) CALL ABOR1(' TRNTOM : ERROR IN MPE_RECV')

! Copy data from global buffer

  IPOS = 0
  DO JM=0,KNCMAX
    IF (NPROCM(JM)  ==  MYPROC ) THEN
      DO JN=JM,KNCMAX
        IF (NPROCM(JN)  ==  IRECV) THEN
          IF (JM  ==  0) THEN
            DO JFL=1,KFLDSUR
              IPOS = IPOS +1
              PTAB(JFL,NACM0(0)+JN*2) = ZBUF(IPOS)
            ENDDO
          ELSE
            DO JFL=1,KFLDSUR
              ISP = NACM0(JM)+(JN-JM)*2
              IPOS = IPOS+1
              PTAB(JFL,ISP) = ZBUF(IPOS)
              IPOS = IPOS+1
              PTAB(JFL,ISP+1) = ZBUF(IPOS)
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  ENDDO

  IF(ILRECV /= IPOS) THEN
    CALL ABOR1('TRNTOM: RECEIVED MESSAGE LENGTH DOES NOT MATCH')
  ENDIF

ENDDO

END SUBROUTINE TRNTOM


