SUBROUTINE TRLTOM(PFBUF,PFBUF_IN,KFBUFL,KLENL,KLENM,KSTA,KFIELD)

!**** *trltom * - transposition in Fourierspace

!     Purpose.
!     --------
!              Transpose Fourier coefficients from partitioning
!              over latitudes to partitioning over wave numbers
!              This is done between inverse Legendre Transform
!              and inverse FFT.
!              This is the inverse routine of TRMTOL.

!**   Interface.
!     ----------
!        *call* *trltom(...)*

!        Explicit arguments : PFBUF  - Fourier coefficient buffer. It is
!        --------------------          used for both input and output.
!                                      KSTA 
!                             KFBUFL - Dimension of PFBUF
!                             KLENL  - Size of data sent to other PE's
!                             KLENM  - Size of data recieved from other
!                                      PE's
!                             KSTA   - Start address of data sent to/
!                                      received from other PE's
!                             KFIELD - Number of fields communicated

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified : 97-06-18 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!        Modified : 99-05-28  D.Salmond - Optimise copies. 
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LFAST
USE YOMMP    , ONLY : NPRCIDS  ,NPHASE   ,MYSETW   ,MYSENDA  ,&
            &MYRECVA  ,MYMSGS   ,MYSENDSETA,MYRECVSETA,NCOMBFLEN,MYPROC
USE YOMTAG   , ONLY : MTAGLM
USE YOMMPI   , ONLY : MREALT
USE YOMGT0B  , ONLY : MSTABF   ,NLENGB


IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KFBUFL,KFIELD
INTEGER_M,INTENT(IN)  :: KLENL(1:NPRTRW+1)
INTEGER_M,INTENT(IN)  :: KLENM(1:NPRTRW+1)
INTEGER_M,INTENT(IN)  :: KSTA (1:NPRTRW+1)
REAL_B   ,INTENT(INOUT)  :: PFBUF(:)
REAL_B   ,INTENT(INOUT)  :: PFBUF_IN(:)
! === END OF INTERFACE BLOCK ===
INTEGER_M :: INFS(NPRTRW)
REAL_B :: ZCOMBUF(KFBUFL)

LOGICAL LWAITRECV(NPRTRW-1)
INTEGER_M :: ISENT    (NPRTRW-1)
INTEGER_M :: IRCVD    (NPRTRW-1)
INTEGER_M :: ISENDTOT (NPRTRW-1)
INTEGER_M :: IRECVTOT (NPRTRW-1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, ICOMBFLENP, IERR, IFIRS1, IFIRSK1,&
             &IFIRSK2, IFIRST, IK1, IK2, ILAST, ILAST1, &
             &ILEN, ILENOL, ILREC, IP, IP1, IPOS, IPOSB, &
             &IREC, IRECD, IRECSET, IRECV, IRECVSET, ISEND, &
             &ISENDSET, ISTA, ISTAR, ITAG, ITREC, J, J1, &
             &JHASE, JK, JROCA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LDONE, LEXIST, LWAIT, LRECV



!     ------------------------------------------------------------------


IBUFLEN=KFBUFL

IF( NPHASE  ==  1 )THEN

!     transposition for nphase .eq. 1
!     -------------------------------


! Set maximum transfer length

  IF( NPRTRW > 1 )THEN
    ICOMBFLENP=NCOMBFLEN/(3*NPRTRW-4)
  ENDIF

! Mark all processors as having no outstanding receives,
! nothing sent or received.

  DO J=1,NPRTRW-1
    ISENDSET=MYSENDSETA(J)
    LWAITRECV(J)=.FALSE.
    ISENT(J)=0
    IRCVD(J)=0
    ISENDTOT(J)=KLENL(ISENDSET)*KFIELD
    IRECVTOT(J)=KLENM(ISENDSET)*KFIELD
  ENDDO
  LDONE=.FALSE.
  ITAG=MTAGLM

! Avoid conflict of different send and receive KSTA locations by
! taking a copy of all of PFBUF, and using ZCOMBUF for sends and
! PFBUF for receives

  ILEN=KLENL(MYSETW)*KFIELD
  ISTA=KSTA(MYSETW)*KFIELD+1
  PFBUF(ISTA:ISTA+ILEN-1)=PFBUF_IN(ISTA:ISTA+ILEN-1)


! Loop over the number of processors we need to communicate with

  DO WHILE( .NOT.LDONE )

    LDONE=.TRUE.


! Send loop.............................................................


    DO J=1,NPRTRW-1

! Check if there is no outstanding receive, and we have data to send

      IF( .NOT.LWAITRECV(J).AND.ISENDTOT(J)-ISENT(J) > 0 )THEN

        LDONE=.FALSE.

        ISEND=MYSENDA(J)
        ISENDSET=MYSENDSETA(J)
        ILEN=MIN(ICOMBFLENP,ISENDTOT(J)-ISENT(J))
        ISTA=KSTA(MSTABF(ISENDSET))*KFIELD+ISENT(J)+1

        CALL MPE_SEND(PFBUF_IN(ISTA),ILEN,MREALT,NPRCIDS(ISEND),&
         &ITAG,0,0,0,IERR)
        IF( IERR < 0 )THEN
          CALL ABOR1('TRLTOM : ERROR IN MPE_SEND')
        ENDIF

        ISENT(J)=ISENT(J)+ILEN

      ENDIF

    ENDDO


!  Receive loop.........................................................


! Check if there is data to receive

    LRECV=.FALSE.
    DO J=1,NPRTRW-1
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        LRECV=.TRUE.
        LDONE=.FALSE.
      ENDIF
    ENDDO

    IF( LRECV )THEN

! Probe and wait for a message from anybody

      IRECV=-1
      LWAIT=.TRUE.
      CALL MPE_PROBE(IRECV,ITAG,0,LWAIT,LEXIST,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1('TRLTOM: ERROR IN MPE_PROBE WAIT=T')
      ENDIF

    ENDIF

! A message should now be ready to be received

    DO J=1,NPRTRW-1
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        IRECV=MYSENDA(J)
        LWAIT=.FALSE.
        CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
        IF( IERR < 0 )THEN
          CALL ABOR1('TRLTOM: ERROR IN MPE_PROBE WAIT=F')
        ENDIF
        IF( LEXIST )THEN
          IRECVSET=MYRECVSETA(J)
          ILEN=MIN(ICOMBFLENP,IRECVTOT(J)-IRCVD(J))
          ISTA=KSTA(MSTABF(IRECVSET))*KFIELD+IRCVD(J)+1
          CALL MPE_RECV(PFBUF(ISTA),IBUFLEN,MREALT,NPRCIDS(IRECV),&
           &ITAG,0,0,0,ILREC,IRECD,ITREC,IERR)
          IF( IERR < 0 )THEN
            CALL ABOR1('TRLTOM : ERROR IN MPE_RECV')
          ENDIF
          IF( ILREC /= ILEN )THEN
            CALL ABOR1('TRLTOM:RECEIVED MESSAGE LENGTH ERROR')
          ENDIF
          IRCVD(J)=IRCVD(J)+ILEN
          LWAITRECV(J)=.FALSE.
        ELSE
! Expecting data but none found, set outstanding receive flag
          LWAITRECV(J)=.TRUE.
        ENDIF
      ELSE
! No data to receive
        LWAITRECV(J)=.FALSE.
      ENDIF
    ENDDO


  ENDDO


ELSE

!     recursive transposition ( for .nphase .ge. 2 )
!     ----------------------------------------------

!     definition of the  two clusters of processors
!     ---------------------------------------------
  IFIRST=1
  ILAST=NPRTRW
  IFIRS1=1
  ILAST1=NPRTRW
  ILEN=NPRTRW/2
  ILENOL=NPRTRW
  IF( MYSETW  >=  IFIRST+ILEN )THEN
    IFIRST=IFIRST+ILEN
    ILAST1=ILAST-ILEN
  ELSE
    ILAST=ILAST-ILEN
    IFIRS1=IFIRST+ILEN
  ENDIF

  DO JROCA=1,NPRTRW
    INFS(JROCA)=MYSETW
  ENDDO

!     recursive phases of the transposition
!     -------------------------------------

  DO JHASE=1,NPHASE-1

!    copy data to be sent into ZCOMBUF
!    -------------------------------

    IFIRSK1=MOD(IFIRS1-1,ILENOL)+1
    IFIRSK2=IFIRSK1
    IK1=2 ** (JHASE-1)
    IPOSB=0
    DO JK=1,IK1
      DO J=IFIRS1,ILAST1
        IP=IFIRSK1 + J - IFIRS1
        IPOS=NLENGB(J,INFS(IP))*KFIELD
        ISTA=KSTA(MSTABF(IP))*KFIELD
        DO J1=1,IPOS
          ZCOMBUF(IPOSB+J1)=PFBUF_IN(ISTA+J1)
        ENDDO
        IPOSB=IPOSB + IPOS
      ENDDO
      IFIRSK1=IFIRSK1 + ILENOL
    ENDDO

!        exchange messages
!        -----------------
    IF( KFIELD > 0 )THEN
      CALL MPE_SEND(ZCOMBUF,IPOSB,MREALT,&
       &NPRCIDS(MYSENDA(JHASE)),&
       &MTAGLM,0,0,0,IERR)
      IF( IERR < 0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_SEND')
      CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,&
       &NPRCIDS(MYRECVA(JHASE)),&
       &MTAGLM,0,0,0,ILREC,IRECD,ITAG,IERR)
      IF( IERR < 0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_RECV')
    ENDIF

!    copy received data into PFBUF
!    ------------------------------
    IFIRSK1=IFIRSK2
    IPOSB=0
    DO JK=1,IK1
      DO J=IFIRST,ILAST
        IP=IFIRSK1 + J - IFIRST
        IPOS=NLENGB(J,MYMSGS(JK+IK1-1))*KFIELD
        INFS(IP)=MYMSGS(JK+IK1-1)
        ISTAR=KSTA(MSTABF(IP))*KFIELD
        DO J1=1,IPOS
          PFBUF(ISTAR+J1)=ZCOMBUF(IPOSB+J1)
        ENDDO
        IPOSB=IPOSB + IPOS
      ENDDO
      IFIRSK1=IFIRSK1 + ILENOL
    ENDDO

!    check received message length
!    -----------------------------

    IF( KFIELD > 0.AND. ILREC /= IPOSB )THEN
      CALL ABOR1(' TRLTOM:RECEIVED MESSAGE LENGTH DOES NOT MATCH')
    ENDIF

!     refinement of the clusters of processors
!     ----------------------------------------

    ILENOL=ILEN
    IF( JHASE  <  NPHASE-1 )THEN
      ILEN=ILEN / 2
      IF( MYSETW  >=  IFIRST+ILEN )THEN
        IFIRS1=IFIRST
        IFIRST=IFIRST + ILEN
        ILAST1=ILAST - ILEN
      ELSE
        ILAST1=ILAST
        ILAST=ILAST - ILEN
        IFIRS1=IFIRST + ILEN
      ENDIF
    ENDIF

  ENDDO


!     complete the transposition inside clusters
!     ------------------------------------------

  IK1=2 ** (NPHASE-1)
  IK2=IK1

  DO J=0,ILAST-IFIRST-1

    ISEND=MYSENDA(NPHASE+J)
    IREC=MYRECVA(NPHASE+J)
    ISENDSET=MYSENDSETA(NPHASE+J)
    IRECSET=MYRECVSETA(NPHASE+J)

!     copy data to be sent into ZCOMBUF
!     -------------------------------

    IP=MOD(ISENDSET-1,ILENOL)+1
    IP1=IP
    IPOSB=0
    DO JK=1,IK1
      IPOS=NLENGB(ISENDSET,INFS(IP))*KFIELD
      ISTA=KSTA(MSTABF(IP))*KFIELD
      DO J1=1,IPOS
        ZCOMBUF(IPOSB+J1)=PFBUF_IN(ISTA+J1)
      ENDDO
      IPOSB=IPOSB + IPOS
      IP=IP + ILENOL
    ENDDO

!        exchange messages
!        -----------------

    IF( KFIELD > 0 )THEN
      CALL MPE_SEND(ZCOMBUF,IPOSB,MREALT,NPRCIDS(ISEND),MTAGLM,0,0,0,IERR)
      IF( IERR < 0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_SEND')
      CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IREC),&
       &MTAGLM,0,0,0,ILREC,IRECD,ITAG,IERR)
      IF( IERR < 0 ) CALL ABOR1(' TRLTOM : ERROR IN MPE_RECV')
    ENDIF

!        copy received data into PFBUF
!        ------------------------------

    IP=MOD(IRECSET-1,ILENOL)+1
    IPOSB=0
    DO JK=1,IK1
      IPOS=NLENGB(MYSETW,MYMSGS(JK+IK2-1))*KFIELD
      ISTAR=KSTA(MSTABF(IP1))*KFIELD
      DO J1=1,IPOS
        PFBUF(ISTAR+J1)=ZCOMBUF(IPOSB+J1)
      ENDDO
      IPOSB=IPOSB + IPOS
      IP=IP + ILENOL
      IP1=IP1 + ILENOL
    ENDDO
    IK2=IK2 + IK1

!    check that received message has correct length
!    ----------------------------------------------

    IF( KFIELD > 0.AND. ILREC /= IPOSB )THEN
      CALL ABOR1(' TRLTOM:RECEIVED MESSAGE LENGTH DOES NOT MATCH')
    ENDIF

  ENDDO

ENDIF


! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF( NPROC > 1.AND..NOT.LFAST )THEN
  CALL MPE_BARRIER(IERR)
  IF( IERR /= 0 )THEN
    CALL ABOR1('TRLTOM: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF

RETURN
END SUBROUTINE TRLTOM
