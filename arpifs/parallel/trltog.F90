SUBROUTINE TRLTOG(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,KFIELD,KFLEN&
       & ,KFFIELDS)

!**** *trltog * - transposition of grid point data from latitudinal
!                 to column structure. This takes place between inverse
!                 FFT and grid point calculations. 
!                 TRLTOG is the inverse of TRGTOL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *trltog(...)

!        Explicit arguments :
!        --------------------
!           PGLAT    -  Latitudinal data ready for direct FFT (input)
!           PGCOL    -  Blocked grid point data    (output)
!           KLATFLDS -  Latitude range for Fourier data   (input)
!           KCOLFLDS -  Number of grid point fields  (input)
!           KBUFLEN  -  Length of communication buffer (input)  
!           KVAR     -  Number of field types to be transposed   (input)
!           KFIELD   -  Field range for each field type   (input)
!           KFLEN    -  dimension     (input)
!           KFFIELDS -  dimension for max number of fields (input)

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
!        Original  : 95-10-01
!        D.Dent    : 97-08-04 Reorganisation to allow NPRTRV
!                             to differ from NPRGPEW
!        =99-03-29= Mats Hamrud and Deborah Salmond
!                   JUMP in FFT's changed to 1
!                   INDEX introduced and ZCOMBUF not used for same PE
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NPROMAG  ,NGPBLKS
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRNS  ,NPRTRV   ,LFAST
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,NULTPP   ,&
            &NPTRLS   ,NSTA     ,NONL     ,NPTRFRSTLAT,&
            &NFRSTLAT ,NLSTLAT  ,NGPTRSEND,NGPTRRECV,&
            &NPTRFLOFF,NGPTROFF ,&
            &LSPLIT   ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGLG
USE YOMMPI   , ONLY : MREALT
USE YOMSC2   , ONLY : NSTABUF
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE



INTEGER_M,INTENT(IN)  :: KLATFLDS,KCOLFLDS,KBUFLEN,KFLEN
INTEGER_M,INTENT(IN)  :: KFFIELDS
REAL_B,INTENT(IN)     :: PGLAT(KFFIELDS,NPROMAG)
REAL_B,INTENT(OUT)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
INTEGER_M,INTENT(IN)  :: KFIELD(2,KFLEN,NPRTRV), KVAR(NPRTRV)

REAL_B,ALLOCATABLE :: ZCOMBUFS(:),ZCOMBUFR(:)

INTEGER_M :: ISENT    (NPROC)
INTEGER_M :: IRCVD    (NPROC)
INTEGER_M :: ISENDTOT (NPROC)
INTEGER_M :: IRECVTOT (NPROC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IFIRST, IFIRSTLAT, IFLD, IFLDS, IGL, IGLL,&
             &ILAST, ILASTLAT, ILRECV, IPE, IPOS, IPROCA, &
             &IPROCB, IRCVTG, IRECV, IRECVD, IRECVSET, &
             &IROCV, ISEND, ISENDSET, ITAG, J, JBLK, JFLD, &
             &JGL, JK, JL, JLOOP, JPRTRNS, JROCV, JVAR
INTEGER_M :: II,INDOFFX,ILEN,IBUFLENS,IBUFLENR,INRECV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LDONE, LEXIST, LWAIT, LRECV
INTEGER_M :: INDEX(NPROMAG),INDOFF(NPROC),IFLDOFF(KCOLFLDS)
INTEGER_M :: IRECV_FLD_START,IRECV_FLD_END
INTEGER_M :: ISEND_FLD_START(NPROC),ISEND_FLD_END
INTEGER_M :: ICOMBFLEN
INTEGER_M :: INUMFLDS
INTEGER_M :: IPROCS_COMM_MAX



!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------


LDONE=.FALSE.
ITAG=MTAGLG

INDOFFX = 0
IBUFLENS = 0
IBUFLENR = 0
INRECV = 0

DO IPE=1,NPROC

  CALL PE2SET(IPE,IPROCA,IPROCB,JPRTRNS,JROCV)
  IRECVSET = JROCV
  ISEND=IPE
  ISENDSET=IPROCA
  ISENT(IPE)=0
  IRCVD(IPE)=0

!             count up expected number of fields
  IPOS = 0
  DO JVAR=1,KVAR(IRECVSET)
    IPOS=IPOS+KFIELD(2,JVAR,IRECVSET)-KFIELD(1,JVAR,IRECVSET)+1
  ENDDO
  IRECVTOT(IPE)=NGPTRRECV(JPRTRNS)*IPOS

  IF(IRECVTOT(IPE) > 0 .AND. MYPROC /= IPE) INRECV = INRECV + 1

  IF( IPE /= MYPROC) IBUFLENR=MAX(IBUFLENR,IRECVTOT(IPE))

  IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(ISENDSET))
  ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,NLSTLAT(ISENDSET))

  IPOS=0
  DO JGL=IFIRSTLAT,ILASTLAT
    IGL=NPTRFRSTLAT(ISENDSET)+JGL-NFRSTLAT(ISENDSET)
    IPOS=IPOS+NONL(IGL,IPROCB)
  ENDDO

  ISENDTOT(IPE)=IPOS*KLATFLDS
  IF( IPE /= MYPROC) IBUFLENS=MAX(IBUFLENS,ISENDTOT(IPE))

  IF(IPOS > 0) THEN
    INDOFF(IPE) = INDOFFX
    INDOFFX = INDOFFX+IPOS
    IPOS = 0
    DO JGL=IFIRSTLAT,ILASTLAT
      IGL=NPTRFRSTLAT(ISENDSET)+JGL-NFRSTLAT(ISENDSET)
      IGLL=JGL-NPTRLS(MYSETW)+1
      DO JL=NSTA(IGL,IPROCB)+NSTABUF(IGLL),&
       &NSTA(IGL,IPROCB)+NSTABUF(IGLL)+NONL(IGL,IPROCB)-1
        IPOS=IPOS+1
        INDEX(IPOS+INDOFF(IPE))=JL
      ENDDO
    ENDDO
  ENDIF
ENDDO

IPROCS_COMM_MAX=(NPRTRNS/NPRGPNS+1)*NPRTRV

ICOMBFLEN=NCOMBFLEN/IPROCS_COMM_MAX

IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN))
IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN))


! Send loop.............................................................

DO J=1,NPROC
  ISEND_FLD_START(J)=1
ENDDO 

DO WHILE( .NOT.LDONE ) 
LDONE=.TRUE.  

! 
! loop over the number of processors we need to communicate with 
! NOT MYPROC 
! 

J=MYPROC 
DO JLOOP=1,NPROC-1 
  J=J+1 
  IF(J > NPROC) THEN
    J=J-NPROC
  ENDIF

! Check if we have data to send

  IF(ISENDTOT(J)-ISENT(J) > 0 )THEN

    CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,JROCV)
    ISEND=J
    ISENDSET=IPROCA

    ILEN = ISENDTOT(ISEND)/KLATFLDS

    INUMFLDS=ICOMBFLEN/ILEN

    ISEND_FLD_END=MIN(KLATFLDS,ISEND_FLD_START(J)+INUMFLDS-1)

    DO JL=1,ILEN
      II = INDEX(INDOFF(ISEND)+JL)
      DO JFLD=ISEND_FLD_START(J),ISEND_FLD_END
        ZCOMBUFS(JL+(JFLD-ISEND_FLD_START(J))*ILEN)=PGLAT(JFLD,II)
      ENDDO
    ENDDO

    ZCOMBUFS(-1)=ISEND_FLD_START(J)
    ZCOMBUFS(0)=ISEND_FLD_END

    IPOS = ILEN*(ISEND_FLD_END-ISEND_FLD_START(J)+1)

    ISEND_FLD_START(J)=ISEND_FLD_END+1

    LDONE=.FALSE.

    CALL MPE_SEND(ZCOMBUFS(-1),IPOS+2,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF(IERR < 0) CALL ABOR1(' TRLTOG : ERROR IN MPE_SEND')
    ISENT(J)=ISENT(J)+IPOS
  ENDIF
ENDDO


!  Receive loop.........................................................


! Check if there is data to receive

  LRECV=.FALSE.
  DO J=1,NPROC
    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
      LRECV=.TRUE.
    ENDIF
  ENDDO

  IF( LRECV )THEN

! Probe and wait for a message from anybody

    IRECV=-1
    LWAIT=.TRUE.
    IF(INRECV > 1) THEN
      CALL MPE_PROBE(IRECV,ITAG,0,LWAIT,LEXIST,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1('TRLTOG: ERROR IN MPE_PROBE WAIT=T')
      ENDIF
    ENDIF

  ENDIF

! A message should now be ready to be received
!
! loop over the number of processors we need to communicate with
! For MYPROC copy straight from PGLAT to PGCOL
!
  J=MYPROC-1
  DO JLOOP=1,NPROC
    J=J+1
    IF(J > NPROC) THEN
      J=J-NPROC
    ENDIF

! Check if there is data to receive

    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
      CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,IROCV)
      IRECVSET = IROCV

! There is data to receive, probe for a message

      IRECV=J
      LWAIT=.FALSE.

      IF(INRECV > 1 .AND. MYPROC /= IRECV) THEN
        CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
        IF( IERR < 0 )CALL ABOR1('TRLTOG: ERROR IN MPE_PROBE WAIT=F')
      ELSE
        LEXIST=.TRUE.
      ENDIF

! If a message exists, receive it, otherwise flag an outstanding receive

      IF( LEXIST )THEN

!*   copy data from buffer to column structure

        IF (IRECV /= MYPROC) THEN

!*   receive message

          LDONE=.FALSE.

          CALL MPE_RECV(ZCOMBUFR(-1),ICOMBFLEN+2,MREALT,&
           &NPRCIDS(IRECV),ITAG,0,0,0,ILRECV,IRECVD,IRCVTG,IERR)
          IF(IERR < 0) CALL ABOR1(' TRLTOG : ERROR IN MPE_RECV')
  
          IRECV_FLD_START=ZCOMBUFR(-1)
          IRECV_FLD_END  =ZCOMBUFR(0)

          IFLD=0
          IPOS=0
          DO JVAR=1,KVAR(IRECVSET)
            DO JFLD=KFIELD(1,JVAR,IRECVSET),KFIELD(2,JVAR,IRECVSET)
              IF (IFLD == IRECV_FLD_END) EXIT
              IFLD=IFLD+1
              IF (IFLD >= IRECV_FLD_START) THEN
                DO JBLK=1,NGPBLKS
                  IFIRST=NGPTRSEND(1,JBLK,JPRTRNS)
                  IF(IFIRST > 0) THEN
                    ILAST=NGPTRSEND(2,JBLK,JPRTRNS)
                    DO JK=IFIRST,ILAST
                      IPOS=IPOS+1
                      PGCOL(JK,JFLD,JBLK)=ZCOMBUFR(IPOS)
                    ENDDO
                  ENDIF
                ENDDO
              ENDIF
            ENDDO
          ENDDO
    
          INRECV = INRECV -1
    
          IF( ILRECV /= IPOS+2 )THEN
            WRITE(NULOUT,*) MYPROC,' receiving ',ILRECV,'expected ',IPOS
            CALL ABOR1('TRLTOG: RECEIVED MESSAGE OF INCORRECT LENGTH')
          ENDIF
  
          IRCVD(J)=IRCVD(J)+IPOS
  
        ELSE

          IFLDS=0
          DO JVAR=1,KVAR(IRECVSET)
            DO JFLD=KFIELD(1,JVAR,IRECVSET),KFIELD(2,JVAR,IRECVSET)
              IFLDS=IFLDS+1
              IFLDOFF(IFLDS)=JFLD
            ENDDO
          ENDDO

!$OMP PARALLEL DO PRIVATE(JBLK,IFIRST,ILAST,JFLD,IFLD,JK,IPOS)
          DO JBLK=1,NGPBLKS
            IFIRST=NGPTRSEND(1,JBLK,JPRTRNS)
            IF(IFIRST > 0) THEN
              ILAST=NGPTRSEND(2,JBLK,JPRTRNS)
              DO JFLD=1,IFLDS
                IFLD=IFLDOFF(JFLD)
                DO JK=IFIRST,ILAST
                  IPOS=INDOFF(MYPROC)+NGPTROFF(JBLK)+JK-IFIRST+1
                  PGCOL(JK,IFLD,JBLK) = PGLAT(JFLD,INDEX(IPOS))
                ENDDO
              ENDDO
            ENDIF
          ENDDO
!$OMP END PARALLEL DO

          IRCVD(J)=IRECVTOT(J)

        ENDIF

      ELSE

! Expecting data but none found, set outstanding receive flag

        LDONE=.FALSE.

      ENDIF

    ENDIF

  ENDDO


ENDDO

IF (IBUFLENS > 0) DEALLOCATE(ZCOMBUFS)
IF (IBUFLENR > 0) DEALLOCATE(ZCOMBUFR)

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF( NPROC > 1.AND.(LSPLIT.OR.NPRTRV > 1).AND..NOT.LFAST)THEN
  CALL MPE_BARRIER(IERR)
  IF( IERR /= 0 )THEN
    CALL ABOR1('TRLTOG: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF


RETURN
END SUBROUTINE TRLTOG
