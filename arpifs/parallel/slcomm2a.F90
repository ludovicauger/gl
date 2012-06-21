SUBROUTINE SLCOMM2A(KSLWIDE,KASLB1,KSLPROCS,KSLMPBUFSZ,KSLRPT,&
 & KSLSPT,KSLSENDPOS,KSLRECVPOS,KSENDPTR,KRECVPTR,KSLCOMM,&
 & KFIXFLD,KMASK1,KMASK2,KMASK2A,KMASK3,&
 & KFLDSLB,LDINC,PB1A,KFIELD_TYPE)  
!****-------------------------------------------------------------------
!**** *SLCOMM2A* - Interpolation buffer communication
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!           This routine is called to perform the inter-processor 
!     communication required for schemes needing horizontal interpolations.

!**   Interface.
!     ----------
!        *CALL* *SLCOMM2A

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSLWIDE        - number of rows the model lagged part runs behind.
!          KASLB1         - local inner dimension of interpolation buffer.
!          KSLPROCS       - number of processors to communicate with.
!          KSLMPBUFSZ     - communications buffer size.
!          KSLRPT         - dimension for KSLRECVPOS.
!          KSLSPT         - dimension for KSLSENDPOS.
!          KSLSENDPOS     - the addresses within the interpolation buffer 
!                           of point sent from this PE.
!          KSLRECVPOS     - the addresses within the interpolation buffer 
!                           of point received on this PE.
!          KSENDPTR       - pointer to the first point for each of the PE's 
!                           that has to receive interpolation halo-data from 
!                           this. Used for addressing KSLSENDPOS().
!          KRECVPTR       - pointer to the first point for each of the PE's 
!                           that are sending interpolation halo-data to this PE.
!                           Used for addressing KSLRECVPOS().
!          KSLCOMM        - interpolation buffer communication: list of the
!                           processors this processor has to communicate with.
!          KFLDSLB        - number of fields in interpolation buffer.
!          KFIXFLD        - description of 'fixed' fields. (fields not sent/
!                           received)
!          KMASK1         - Masks for on demand-comms
!          KMASK2/2A      - Masks for on demand-comms
!          KMASK3         - Masks for on demand-comms
!          LDINC          - increment flag for interpolation buffer
!          KFIELD_TYPE    - Field Type
!                           - 1 for 32 point stencil
!                           - 2 for  8 point stencil
!        INPUT/OUTPUT:
!          PB1A           - interpolation buffer.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!       Copy of SLCOMM2 for 'on demand' Semi-Lagrangian Communications
!       Special version which only communicates data necessary for stencil

!     Externals.
!     ----------
!        MPL_BARRIER,  MPL_SEND, MPL_RECV, MPL_WAIT
!                                   - Communication Interface

!        Is called by SCAN2MDM, SCAN2MTL, CPCLIMO, CPCLIMI, FPMODPREC

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond and John Hague

!     Modifications
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        00-09-01  D.Dent:  conversion from MPE to MPL
!        01-11-23  Deborah Salmond  LIMP_NOOLAP Option for non-overlapping 
!                                    message passing and buffer packing
!        26-05-02  Deborah Salmond  Memory save for LIMP_NOOLAP
!        02-10-01  G.Mozdzynski     support for radiation on-demand comms
!        G.Mozdzynski  10-Nov-2005 Optimised OpenMP parallelisation
!        M.Jidane 09-04-2006 : Cleaning CY31

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN, LIMP, LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGSLAG
USE YOMGSTATS, ONLY : LBARRIER_STATS
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLPROCS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLRPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLSPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB 
INTEGER(KIND=JPIM)               :: KSLWIDE ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLMPBUFSZ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLSENDPOS(KSLSPT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLRECVPOS(KSLRPT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENDPTR(KSLPROCS+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRECVPTR(KSLPROCS+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLCOMM(KSLPROCS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIXFLD(2) 
INTEGER(KIND=JPIM)               :: KMASK1(KASLB1+4) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KMASK2(KASLB1+4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMASK2A(KASLB1+4) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KMASK3(KASLB1+4) 
LOGICAL           ,INTENT(IN)    :: LDINC 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1A(KASLB1,KFLDSLB) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD_TYPE(KFLDSLB) 
REAL(KIND=JPRB),ALLOCATABLE :: ZSENDBUF(:),ZRECVBUF(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSENDBF(:),ZRECVBF(:)

INTEGER(KIND=JPIM) :: IRECVMAP(0:KSLRPT,KSLPROCS)
INTEGER(KIND=JPIM) :: ISENDMAP(0:KSLSPT,KSLPROCS)

INTEGER(KIND=JPIM) :: ISENT    (KSLPROCS)
INTEGER(KIND=JPIM) :: IRCVD    (KSLPROCS)
INTEGER(KIND=JPIM) :: ISENDTOT (KSLPROCS)
INTEGER(KIND=JPIM) :: IRECVTOT (KSLPROCS)
INTEGER(KIND=JPIM) :: ISENDREQ (KSLPROCS)
INTEGER(KIND=JPIM) :: JPOS     (KSLPROCS)
INTEGER(KIND=JPIM) :: JSEND    (KSLPROCS)
INTEGER(KIND=JPIM) :: ISEND_POS(KSLPROCS)
INTEGER(KIND=JPIM) :: IRECV_POS(KSLPROCS)
INTEGER(KIND=JPIM) :: ILENB    (KSLPROCS,2)
INTEGER(KIND=JPIM) :: IFIXFLD(2)

INTEGER(KIND=JPIM) :: IBEG, IBLK, IBUF, IEND, ILEN, IPOS,&
 & IPT, IRECVPROC, IRLEN(KSLPROCS), ISENDPROC, &
 & ITAG, J, JJ, JFLD, JNUM, ITOT,  INUMFIELDS, &
 & JR, JS, INUMSENT, I_KPOS

INTEGER(KIND=JPIM) :: ISENDCOUNT,IRECVCOUNT
INTEGER(KIND=JPIM),ALLOCATABLE :: IPTA(:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: I_KPOSJ(:,:)

INTEGER(KIND=JPIM) :: JM1, JM2, IFLD

LOGICAL :: LLCOMMDBGL, LLDONE, LLRECV
INTEGER(KIND=JPIM) :: I_MAPSENDTOT, I_MAPRECVTOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!IF(MYPROC == 1)CALL XL__TRBK()

IF (LHOOK) CALL DR_HOOK('SLCOMM2A',0,ZHOOK_HANDLE)

IF(LBARRIER_STATS)THEN
  CALL GSTATS(758,0)
  CALL MPL_BARRIER(CDSTRING='SLCOMM2A:')
  CALL GSTATS(758,1)
ENDIF

CALL GSTATS(1813,0)
IFIXFLD(1)=KFIXFLD(1)
IFIXFLD(2)=KFIXFLD(2)
IBUF=KSLMPBUFSZ

!     Mark all processors as having no outstanding receives,
!     nothing sent or received.

JR=0
JS=0
INUMSENT=0
ISENDCOUNT=0
IRECVCOUNT=0
INUMFIELDS=KFLDSLB-IFIXFLD(2)+IFIXFLD(1)-1

DO J=1,KSLPROCS
  ISENT(J)=0
  IRCVD(J)=0
  ISENDTOT(J)=KSENDPTR(J+1)-KSENDPTR(J)
  IRECVTOT(J)=KRECVPTR(J+1)-KRECVPTR(J)
  IF(ISENDTOT(J) > 0 ) THEN
    JS=JS+1
  ENDIF
  IF(IRECVTOT(J) > 0 ) THEN
    JR=JR+1
  ENDIF
  ISENDCOUNT=MAX(ISENDCOUNT,ISENDTOT(J))
  IRECVCOUNT=MAX(IRECVCOUNT,IRECVTOT(J))
ENDDO

ISENDCOUNT=INUMFIELDS*ISENDCOUNT
IRECVCOUNT=INUMFIELDS*IRECVCOUNT

IF(.NOT.LIMP_NOOLAP)THEN
  IF (JS > 0 ) ALLOCATE (ZSENDBF(0:KSLMPBUFSZ))
  IF (JR > 0 ) ALLOCATE (ZRECVBF(0:KSLMPBUFSZ))
ENDIF



!     Determine the maximum number of grid columns that can be communicated

IBLK=KSLMPBUFSZ/INUMFIELDS

IF( IBLK <= 0 )THEN
  WRITE(NULOUT,'("SLCOMM2A: IBLK <= 0, IBLK=",I6," KSLMPBUFSZ=",I8,&
   & " KFLDSLB=",I6," NCOMBFLEN=",I8)')&
   & IBLK,KSLMPBUFSZ,KFLDSLB,NCOMBFLEN  
  CALL ABOR1('SLCOMM2A: IBLK <= 0, INCREASE NCOMBFLEN')
ENDIF

LLDONE=.FALSE.

ITAG=MTAGSLAG

LLCOMMDBGL=.FALSE.

IF( LLCOMMDBGL )THEN
  DO J=1,KSLPROCS
    WRITE(NULOUT,'("SLCOMM2A: J,KSLCOMM(J),ISENDTOT(J),",&
     & "IRECVTOT(J)=",4I6)')J,KSLCOMM(J),ISENDTOT(J),IRECVTOT(J)  
    CALL FLUSH(NULOUT)
  ENDDO
ENDIF

IF(.NOT.LDINC)THEN
  DO IPT=KASLB1,1,-1
    IF(KMASK2(IPT) == 4) THEN
      KMASK3(IPT  )=MAX(KMASK3(IPT  ),1)
      KMASK3(IPT+1)=2
      KMASK3(IPT+2)=2
      KMASK3(IPT+3)=MAX(KMASK3(IPT+3),1)
    ELSEIF(KMASK2A(IPT) == 2) THEN
      KMASK3(IPT+1)=MAX(KMASK3(IPT+1),1)
      KMASK3(IPT+2)=MAX(KMASK3(IPT+2),1)
    ENDIF
  ENDDO
ELSE
  CALL ABOR1('SLCOMM2A: NOT DONE FOR LDINC')
ENDIF
CALL GSTATS(1813,1)

IF(LIMP_NOOLAP)THEN

  CALL GSTATS(512,0)
  DO J=1,KSLPROCS
    ITOT=0
    ISENDPROC=KSLCOMM(J)
    IBEG=KRECVPTR(J)
    IEND=KRECVPTR(J+1)-1
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      IRECVMAP(JNUM-IBEG+1,J)= KMASK3(IPT)
      IF(KMASK3(IPT) >= 1)ITOT=ITOT+1
    ENDDO
    IRECVMAP(0,J)=ITOT
    IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0 
  ENDDO
  DO J=1,KSLPROCS
    ISENDPROC=KSLCOMM(J)
    ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
    CALL MPL_SEND(IRECVMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC),KTAG=ITAG, &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(J), &
     & CDSTRING='SLCOMM2A: LIMP SEND MAP ' )  
  ENDDO
  DO J=1,KSLPROCS
    IRECVPROC=KSLCOMM(J)
    ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
    CALL MPL_RECV(ISENDMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC),KTAG=ITAG,&
     & KMP_TYPE=JP_BLOCKING_STANDARD, &
     & CDSTRING='SLCOMM2A: LIMP RECV' )  
  ENDDO
  CALL MPL_WAIT(IRECVMAP(:,1),KREQUEST=ISENDREQ(1:KSLPROCS), &
   & CDSTRING='SLCOMM2A: ERROR IN MPL_WAIT FOR MAP')  
  DO J=1,KSLPROCS
    IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0 
  ENDDO
  CALL GSTATS(512,1)

  ISEND_POS(1)=0
  IRECV_POS(1)=0

  DO J=2,KSLPROCS
    ISEND_POS(J)=ISEND_POS(J-1)+ISENDMAP(0,J-1)*INUMFIELDS+1
    IRECV_POS(J)=IRECV_POS(J-1)+IRECVMAP(0,J-1)*INUMFIELDS+1
  ENDDO

  I_MAPSENDTOT=ISEND_POS(KSLPROCS)+ISENDMAP(0,KSLPROCS)*INUMFIELDS
  I_MAPRECVTOT=IRECV_POS(KSLPROCS)+IRECVMAP(0,KSLPROCS)*INUMFIELDS

!     Determine the maximum number of grid columns that can be communicated

  IF (I_MAPSENDTOT > 0 ) ALLOCATE (ZSENDBUF(0:I_MAPSENDTOT))
  IF (I_MAPRECVTOT > 0 ) ALLOCATE (ZRECVBUF(0:I_MAPRECVTOT))

!     Loop over the number of processors we need to communicate with

  ITAG=ITAG+1

!       Pack loop.............................................................

  CALL GSTATS(1121,0)

  ALLOCATE(IPTA(MAX(ISENDCOUNT,IRECVCOUNT),KSLPROCS,2))
  ALLOCATE(I_KPOSJ(KFLDSLB,KSLPROCS))
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP& PRIVATE(J,IRECVPROC,IBEG,IEND,JM1,JM2,JNUM,I_KPOS,JFLD,IFLD,IPOS)
  DO J=1,KSLPROCS
    IF( ISENDTOT(J) > 0 )THEN
      IRECVPROC=KSLCOMM(J)
      IBEG=KSENDPTR(J)
      IEND=KSENDPTR(J+1)-1
      JM1=0
      JM2=0
      DO JNUM=IBEG,IEND
        IF(ISENDMAP((JNUM-KSENDPTR(J)+1),J) >= 1)THEN
          JM1=JM1+1
          IPTA(JM1,J,1)=KSLSENDPOS(JNUM)
        ENDIF
        IF(ISENDMAP((JNUM-KSENDPTR(J)+1),J) == 2)THEN
          JM2=JM2+1
          IPTA(JM2,J,2)=KSLSENDPOS(JNUM)
        ENDIF
      ENDDO
      ILENB(J,1)=JM1
      ILENB(J,2)=JM2
      I_KPOS=0
      DO JFLD=1,KFLDSLB
        IF(JFLD < IFIXFLD(1).OR.JFLD > IFIXFLD(2)) THEN
          I_KPOSJ(JFLD,J)=I_KPOS
          IFLD=KFIELD_TYPE(JFLD)
          IF    (IFLD == 1)THEN
             I_KPOS=I_KPOS+JM1
          ELSEIF(IFLD == 2)THEN
             I_KPOS=I_KPOS+JM2
          ELSE
            WRITE(NULOUT,'("SLCOMM2A: PACK INVALID IFLD=",I6," JFLD=",I6)')&
             &IFLD,JFLD
            CALL ABOR1('SLCOMM2A: PACK INVALID IFLD')
          ENDIF
        ENDIF
      ENDDO
      JPOS(J)=I_KPOS
      IPOS=ISEND_POS(J)
      ZSENDBUF(ISEND_POS(J))=ISENDTOT(J)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2A: SENDING ",I6," TO ",I6,&
         & " ITAG=",I9)')IPOS,IRECVPROC,ITAG
        CALL FLUSH(NULOUT)
      ENDIF
      JSEND(J)=NPRCIDS(IRECVPROC)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2A: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF
  ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,ILEN,I_KPOS,JJ)
  DO JFLD=1,IFIXFLD(1)-1
    DO J=1,KSLPROCS
      IF( ISENDTOT(J) > 0 )THEN
        ILEN=ILENB(J,KFIELD_TYPE(JFLD))
        I_KPOS=ISEND_POS(J)+I_KPOSJ(JFLD,J)
        DO JJ=1,ILEN
          ZSENDBUF(I_KPOS+JJ)=PB1A(IPTA(JJ,J,KFIELD_TYPE(JFLD)),JFLD)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,ILEN,I_KPOS,JJ)
  DO JFLD=IFIXFLD(2)+1,KFLDSLB
    DO J=1,KSLPROCS
      IF( ISENDTOT(J) > 0 )THEN
        ILEN=ILENB(J,KFIELD_TYPE(JFLD))
        I_KPOS=ISEND_POS(J)+I_KPOSJ(JFLD,J)
        DO JJ=1,ILEN
          ZSENDBUF(I_KPOS+JJ)=PB1A(IPTA(JJ,J,KFIELD_TYPE(JFLD)),JFLD)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  DEALLOCATE(IPTA)
  DEALLOCATE(I_KPOSJ)

  CALL GSTATS(1121,1)

!       Send loop.............................................................

  CALL GSTATS(512,0)
  JS=0
  DO J=1,KSLPROCS
    IF( ISENDTOT(J) > 0 )THEN
      JS=JS+1
      CALL MPL_SEND(ZSENDBUF(ISEND_POS(J):ISEND_POS(J)+JPOS(J)),&
       & KDEST=JSEND(J),KTAG=ITAG, &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JS), &
       & CDSTRING='SLCOMM2A: LIMP SEND ' )  
    ENDIF
  ENDDO
  INUMSENT=JS

!       Receive loop.........................................................

  DO J=1,KSLPROCS
    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2A: RECEIVING ",I6," FROM ",I6,&
         & " ITAG=",I9)')ISENDPROC,ITAG  
        CALL FLUSH(NULOUT)
      ENDIF
      ILEN=IRECVTOT(J)*INUMFIELDS
      CALL MPL_RECV(ZRECVBUF(IRECV_POS(J):IRECV_POS(J)+ILEN),&
       & KSOURCE=NPRCIDS(ISENDPROC), &
       & KTAG=ITAG,&
       & KMP_TYPE=JP_BLOCKING_STANDARD,KOUNT=IRLEN(J),&
       & CDSTRING='SLCOMM2A: LIMP RECV' )  
    ENDIF
  ENDDO

!       Wait for all outstanding sends

  IF(INUMSENT > 0) THEN
    CALL MPL_WAIT(ZRECVBUF,KREQUEST=ISENDREQ(1:INUMSENT), &
     & CDSTRING='SLCOMM2A: ERROR IN MPL_WAIT FOR SENDS')  
  ENDIF

  CALL GSTATS(512,1)

!     Unpack loop.............................................................
  CALL GSTATS(1118,0)

  ALLOCATE(IPTA(MAX(ISENDCOUNT,IRECVCOUNT),KSLPROCS,2))
  ALLOCATE(I_KPOSJ(KFLDSLB,KSLPROCS))
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP& PRIVATE(J,ISENDPROC,IBEG,IEND,JM1,JM2,JNUM,I_KPOS,JFLD,IFLD,IPOS)
  DO J=1,KSLPROCS
    IF( IRECVTOT(J) > 0 )THEN
      ISENDPROC=KSLCOMM(J)
      IBEG=KRECVPTR(J)
      IEND=KRECVPTR(J)+ZRECVBUF(IRECV_POS(J))-1
!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F
      JM1=0
      JM2=0
      DO JNUM=IBEG,IEND
        IF(IRECVMAP((JNUM-KRECVPTR(J)+1),J) >= 1)THEN
          JM1=JM1+1
          IPTA(JM1,J,1)=KSLRECVPOS(JNUM)
        ENDIF
        IF(IRECVMAP((JNUM-KRECVPTR(J)+1),J) == 2)THEN
          JM2=JM2+1
          IPTA(JM2,J,2)=KSLRECVPOS(JNUM)
        ENDIF
      ENDDO
      ILENB(J,1)=JM1
      ILENB(J,2)=JM2
      I_KPOS=0
      DO JFLD=1,KFLDSLB
        IF(JFLD < IFIXFLD(1).OR.JFLD > IFIXFLD(2)) THEN
          I_KPOSJ(JFLD,J)=I_KPOS
          IFLD=KFIELD_TYPE(JFLD)
          IF    (IFLD == 1)THEN
             I_KPOS=I_KPOS+JM1
          ELSEIF(IFLD == 2)THEN
             I_KPOS=I_KPOS+JM2
          ELSE
            WRITE(NULOUT,'("SLCOMM2A: UNPACK INVALID IFLD=",I6," JFLD=",I6)')&
             &IFLD,JFLD
            CALL ABOR1('SLCOMM2A: UNPACK INVALID IFLD')
          ENDIF
        ENDIF
      ENDDO
      JPOS(J)=I_KPOS
      IPOS=JPOS(J)
      IF (IPOS+1 /= IRLEN(J)) THEN
        WRITE(NULOUT,'("SLCOMM2A: RECV MESSAGE LENGTH ERROR, ",&
         & "ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
         & ISENDPROC,IPOS,IRLEN(J)
        CALL ABOR1('SLCOMM2A: RECV MESSAGE LENGTH ERROR')
      ENDIF
      IF( LLCOMMDBGL )THEN
        WRITE(NULOUT,'("SLCOMM2A: RECEIVED ",I9," FROM ",I4)')&
         & IRCVD(J),ISENDPROC
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF
  ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,ILEN,I_KPOS,JJ)
  DO JFLD=1,IFIXFLD(1)-1
    DO J=1,KSLPROCS
      IF( IRECVTOT(J) > 0 )THEN
        ILEN=ILENB(J,KFIELD_TYPE(JFLD))
        I_KPOS=IRECV_POS(J)+I_KPOSJ(JFLD,J)
        DO JJ=1,ILEN
          PB1A(IPTA(JJ,J,KFIELD_TYPE(JFLD)),JFLD)=ZRECVBUF(I_KPOS+JJ)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,J,ILEN,I_KPOS,JJ)
  DO JFLD=IFIXFLD(2)+1,KFLDSLB
    DO J=1,KSLPROCS
      IF( IRECVTOT(J) > 0 )THEN
        ILEN=ILENB(J,KFIELD_TYPE(JFLD))
        I_KPOS=IRECV_POS(J)+I_KPOSJ(JFLD,J)
        DO JJ=1,ILEN
          PB1A(IPTA(JJ,J,KFIELD_TYPE(JFLD)),JFLD)=ZRECVBUF(I_KPOS+JJ)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  DEALLOCATE(IPTA)
  DEALLOCATE(I_KPOSJ)

  CALL GSTATS(1118,1)

  IF (ALLOCATED(ZSENDBUF)) DEALLOCATE (ZSENDBUF)
  IF (ALLOCATED(ZRECVBUF)) DEALLOCATE (ZRECVBUF)

ELSE  ! NOT LIMP_NOOLAP

!     Find krecvmap of points needed on my PE and send 

  DO J=1,KSLPROCS
    ITOT=0
    ISENDPROC=KSLCOMM(J)
    IBEG=KRECVPTR(J)
    IEND=KRECVPTR(J+1)-1
    DO JNUM=IBEG,IEND
      IPT=KSLRECVPOS(JNUM)
      IRECVMAP(JNUM-IBEG+1,J)= KMASK3(IPT)
      IF(KMASK3(IPT) >= 1)ITOT=ITOT+1
    ENDDO

    IRECVMAP(0,J)=ITOT
    IF(IRECVMAP(0,J) == 0) IRECVTOT(J)=0 

    ILEN=(KRECVPTR(J+1)-KRECVPTR(J))
    CALL MPL_SEND(IRECVMAP(0:ILEN,J),KDEST=NPRCIDS(ISENDPROC), &
     & KTAG=ITAG,CDSTRING='SLCOMM2A: SEND MAP ' )  
  ENDDO
  
!     Receive ksendmap 
  
  DO J=1,KSLPROCS
    IRECVPROC=KSLCOMM(J)
    ILEN=(KSENDPTR(J+1)-KSENDPTR(J))
    CALL MPL_RECV(ISENDMAP(0:ILEN,J),KSOURCE=NPRCIDS(IRECVPROC), &
     & KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM2A: RECV MAP ' )  

    IF(ISENDMAP(0,J) == 0) ISENDTOT(J)=0 

  ENDDO
  
!     Loop over the number of processors we need to communicate with
  
  IBUF=KSLMPBUFSZ
  ITAG=ITAG+1
  
  DO WHILE( .NOT.LLDONE )
  
    LLDONE=.TRUE.
  
!       Send loop.............................................................
  
    DO J=1,KSLPROCS
  
!         Check if there is no outstanding receive, and we have data to send
  
      IF( ISENDTOT(J)-ISENT(J) > 0 )THEN
        LLDONE=.FALSE.
        IRECVPROC=KSLCOMM(J)
  
        IBEG=KSENDPTR(J)+ISENT(J)
        IEND=KSENDPTR(J+1)-1
  
        IPOS=0
        DO JNUM=IBEG,IEND
          IF(IPOS+INUMFIELDS > KSLMPBUFSZ) EXIT
          IPT=KSLSENDPOS(JNUM)
          IF(ISENDMAP((JNUM-KSENDPTR(J)+1),J) >= 1)THEN
            DO JFLD=1,IFIXFLD(1)-1
              IPOS=IPOS+1
              ZSENDBF(IPOS)=PB1A(IPT,JFLD)
            ENDDO
            DO JFLD=IFIXFLD(2)+1,KFLDSLB
              IPOS=IPOS+1
              ZSENDBF(IPOS)=PB1A(IPT,JFLD)
            ENDDO
          ENDIF
        
        ENDDO
        ZSENDBF(0)=IEND-KSENDPTR(J)+1

        IF( IPOS > IBLK*INUMFIELDS )THEN
          WRITE(NULOUT,'("SLCOMM2A: SEND BUFFER SIZE INTERNAL &
           & ERROR, ",&
           & " IPOS=",I9," IBLK=",I6," KFLDSLB=",I6)')&
           & IPOS,IBLK,KFLDSLB  
          CALL ABOR1('SLCOMM2A: SEND BUFFER SIZE INTERNAL ERROR')
        ENDIF
        IEND=JNUM-1
        ZSENDBF(0)=IEND-KSENDPTR(J)+1
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2A: SENDING ",I6," TO ",I6,&
           & " ITAG=",I9)')IPOS,IRECVPROC,ITAG  
          CALL FLUSH(NULOUT)
        ENDIF
  
        CALL MPL_SEND(ZSENDBF(0:IPOS),KDEST=NPRCIDS(IRECVPROC), &
         & KTAG=ITAG,CDSTRING='SLCOMM2A:')  
        ISENT(J)=IEND-IBEG+1+ISENT(J)
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2A: SENT ",I9," TO ",I4)')ISENT(J),IRECVPROC
          CALL FLUSH(NULOUT)
        ENDIF
      ENDIF
    ENDDO
  
!       Receive loop.........................................................
  
!         Check if there is data to receive
  
    LLRECV=.FALSE.
    DO J=1,KSLPROCS
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
        LLRECV=.TRUE.
        LLDONE=.FALSE.
      ENDIF
    ENDDO
  
    DO J=1,KSLPROCS
  
      IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
  
        ISENDPROC=KSLCOMM(J)
  
        IBEG=KRECVPTR(J)+IRCVD(J)
  
        IBUF=KSLMPBUFSZ
  
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2A: RECEIVING ",I6," FROM ",I6,&
           & " ITAG=",I9)')ILEN,ISENDPROC,ITAG  
          CALL FLUSH(NULOUT)
        ENDIF
  
        CALL MPL_RECV(ZRECVBF(0:IBUF),KSOURCE=NPRCIDS(ISENDPROC),&
         & KTAG=ITAG,KOUNT=IRLEN(J),CDSTRING='SLCOMM2A:' )  

        IEND=ZRECVBF(0)+KRECVPTR(J)-1

!       Extract communication buffer data and place in right position of PB1A.
!       Polar mimics are handled by the routine slextpol.F
  
        IPOS=0
        DO JNUM=IBEG,IEND
          IPT=KSLRECVPOS(JNUM)
          IF(IRECVMAP(JNUM-KRECVPTR(J)+1,J) >= 1)THEN
            DO JFLD=1,IFIXFLD(1)-1
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZRECVBF(IPOS)
            ENDDO
            DO JFLD=IFIXFLD(2)+1,KFLDSLB
              IPOS=IPOS+1
              PB1A(IPT,JFLD)=ZRECVBF(IPOS)
            ENDDO
          ENDIF
        ENDDO
        
        IF (IPOS+1 /= IRLEN(J)) THEN
          WRITE(NULOUT,'("SLCOMM2A: RECV MESSAGE LENGTH ERROR, ",&
           & "ISENDPROC=",I4," IPOS=",I9," IRLEN=",I9)')&
           & ISENDPROC,IPOS,IRLEN(J)  
          CALL ABOR1('SLCOMM2A: RECV MESSAGE LENGTH ERROR')
        ENDIF
  
        IRCVD(J)=IEND-IBEG+1+IRCVD(J)
  
        IF( LLCOMMDBGL )THEN
          WRITE(NULOUT,'("SLCOMM2A: RECEIVED ",I9," FROM ",I4)')&
           & IRCVD(J),ISENDPROC  
          CALL FLUSH(NULOUT)
        ENDIF
  
      ENDIF
  
    ENDDO
  
  ENDDO
  
!     Perform barrier synchronisation to guarantee all processors have
!     completed communication
  
  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SLCOMM2A:')
  ENDIF

  IF (ALLOCATED(ZSENDBF)) DEALLOCATE (ZSENDBF)
  IF (ALLOCATED(ZRECVBF)) DEALLOCATE (ZRECVBF)

ENDIF ! LIMP_NOOLAP

IF (LHOOK) CALL DR_HOOK('SLCOMM2A',1,ZHOOK_HANDLE)

END SUBROUTINE SLCOMM2A

