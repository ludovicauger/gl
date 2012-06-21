SUBROUTINE TRGTOL(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,KFIELD,KFLEN,&
       & KFFIELDS)

!**** *TRGTOL * - transposition of grid point data from column
!                 structure to latitudinal. Reorganize data between
!                 grid point calculations and direct Fourier Transform

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *call* *trgtol(...)

!        Explicit arguments :
!        --------------------
!           PGLAT    -  Latitudinal data ready for direct FFT (output)
!           PGCOL    -  Blocked grid point data    (input)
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
!        Original: 95-10-01 
!        D.Dent  : 97-08-04   Reorganisation to allow
!                             NPRTRV to differ from NPRGPEW 
!                : 98-06-17   add mailbox control logic (from TRLTOM)
!        =99-03-29= Mats Hamrud and Deborah Salmond
!                   JUMP in FFT's changed to 1
!                   INDEX introduced and ZCOMBUF not used for same PE
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NPROMAG  ,NGPBLKS
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRTRNS  ,NPRTRV   ,LFAST
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,MYSETW   ,&
            &NULTPP   ,NPTRLS   ,NSTA     ,NONL     ,NPTRFRSTLAT,&
            &NFRSTLAT ,NLSTLAT  ,NGPTRSEND,NGPTRRECV,&
            &NPTRFLOFF,LSPLIT   ,NCOMBFLEN,NGPTROFF
USE YOMTAG   , ONLY : MTAGGL
USE YOMMPI   , ONLY : MREALT
USE YOMSC2   , ONLY : NSTABUF


IMPLICIT NONE



INTEGER_M,INTENT(IN) :: KLATFLDS,KCOLFLDS,KBUFLEN
INTEGER_M,INTENT(IN) :: KFFIELDS
REAL_B,INTENT(OUT)   :: PGLAT(KFFIELDS,NPROMAG)
REAL_B,INTENT(IN)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
INTEGER_M,INTENT(IN) :: KFLEN,KFIELD(2,KFLEN,NPRTRV), KVAR(NPRTRV)

REAL_B,ALLOCATABLE :: ZCOMBUFS(:),ZCOMBUFR(:)

INTEGER_M :: ISENT    (NPROC)
INTEGER_M :: IRCVD    (NPROC)
INTEGER_M :: ISENDTOT (NPROC)
INTEGER_M :: IRECVTOT (NPROC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IFIRST, IFIRSTLAT, IGL, IGLL, ILAST,&
             &ILASTLAT, ILEN, ILRECV, IPE, IPOS, IPROCA, &
             &IPROCB, IRCVTG, IRECV, IRECVD, IRECVSET, &
             &IROCV, ISEND, ISENDSET, ITAG, J, JBLK, JFLD, &
             &JGL, JK, JL, JLOOP, JPRTRNS, JROCV, JVAR, IFLD, &
             &IFLDS, II, INDOFFX, IBUFLENS, IBUFLENR, INRECV


!     LOCAL LOGICAL SCALARS
LOGICAL :: LDONE, LEXIST, LWAIT, LRECV
INTEGER_M :: INDEX(NPROMAG),INDOFF(NPROC),IFLDOFF(KCOLFLDS)
INTEGER_M :: ISEND_FLD_TOTAL(NPROC),ISEND_FLD_START(NPROC),ISEND_FLD_END
INTEGER_M :: IRECV_FLD_START,IRECV_FLD_END
INTEGER_M :: ICOMBFLEN
INTEGER_M :: INUMFLDS
INTEGER_M :: IPROCS_COMM_MAX

!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------

LDONE=.FALSE.

ITAG=MTAGGL

INDOFFX = 0
IBUFLENS = 0
IBUFLENR = 0
INRECV = 0

DO IPE=1,NPROC

  CALL PE2SET(IPE,IPROCA,IPROCB,JPRTRNS,JROCV)
  IRECVSET = IPROCA
  ISEND=IPE
  ISENDSET=JROCV
  ISENT(IPE)=0
  IRCVD(IPE)=0

!             count up expected number of fields
  IPOS=0
  DO JVAR=1,KVAR(ISENDSET)
    IPOS=IPOS+KFIELD(2,JVAR,ISENDSET)-KFIELD(1,JVAR,ISENDSET)+1
  ENDDO
  ISEND_FLD_TOTAL(IPE)=IPOS
  ISENDTOT(IPE)=NGPTRRECV(JPRTRNS)*IPOS

  IF( IPE /= MYPROC) IBUFLENS=MAX(IBUFLENS,ISENDTOT(IPE))

  IFIRSTLAT=MAX(NPTRLS(MYSETW),NFRSTLAT(IRECVSET))
  ILASTLAT =MIN(NPTRLS(MYSETW)+NULTPP(MYSETW)-1,NLSTLAT(IRECVSET))

  IPOS=0
  DO JGL=IFIRSTLAT,ILASTLAT
    IGL=NPTRFRSTLAT(IRECVSET)+JGL-NFRSTLAT(IRECVSET)
    IPOS=IPOS+NONL(IGL,IPROCB)
  ENDDO
  
  IRECVTOT(IPE)=IPOS*KLATFLDS

  IF(IRECVTOT(IPE) > 0 .AND. MYPROC /= IPE) INRECV = INRECV + 1

  IF( IPE /= MYPROC) IBUFLENR=MAX(IBUFLENR,IRECVTOT(IPE))

  IF(IPOS > 0) THEN
    INDOFF(IPE) = INDOFFX
    INDOFFX = INDOFFX+IPOS
    IPOS = 0
    DO JGL=IFIRSTLAT,ILASTLAT
      IGL=NPTRFRSTLAT(IRECVSET)+JGL-NFRSTLAT(IRECVSET)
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

IF (IBUFLENR > 0) ALLOCATE(ZCOMBUFR(-1:ICOMBFLEN))
IF (IBUFLENS > 0) ALLOCATE(ZCOMBUFS(-1:ICOMBFLEN))


! Send loop.............................................................

DO J=1,NPROC
ISEND_FLD_START(J)=1
ENDDO

DO WHILE( .NOT.LDONE )

  LDONE=.TRUE.
!
! loop over the number of processors we need to communicate with
! For MYPROC copy straight from PGCOL to PGLAT
!

  J=MYPROC
  DO JLOOP=1,NPROC
    J=J+1
    IF(J > NPROC) THEN
      J=J-NPROC
    ENDIF

! Check if we have data to send

    IF(ISENDTOT(J)-ISENT(J) > 0 )THEN

      CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,JROCV)
      ISEND=J
      ISENDSET=JROCV


      IF (ISEND /= MYPROC) THEN

        INUMFLDS=ICOMBFLEN/NGPTRRECV(JPRTRNS)

        ISEND_FLD_END=MIN(ISEND_FLD_TOTAL(J),ISEND_FLD_START(J)+INUMFLDS-1)

        ZCOMBUFS(-1)=ISEND_FLD_START(J)
        IFLD=0
        IPOS=0
        DO JVAR=1,KVAR(ISENDSET)
          DO JFLD=KFIELD(1,JVAR,ISENDSET),KFIELD(2,JVAR,ISENDSET)

            IF (IFLD == ISEND_FLD_END) EXIT
            IFLD=IFLD+1
            IF (IFLD >= ISEND_FLD_START(J)) THEN
            
            DO JBLK=1,NGPBLKS
              IFIRST=NGPTRSEND(1,JBLK,JPRTRNS)
              IF(IFIRST > 0) THEN
                ILAST=NGPTRSEND(2,JBLK,JPRTRNS)
                DO JK=IFIRST,ILAST
                  IPOS=IPOS+1
                  ZCOMBUFS(IPOS)=PGCOL(JK,JFLD,JBLK)
                ENDDO
              ENDIF
            ENDDO

            ENDIF
          ENDDO
        ENDDO


        ZCOMBUFS(0)=IFLD


        ISEND_FLD_START(J)=IFLD+1


        LDONE=.FALSE.
        CALL MPE_SEND(ZCOMBUFS(-1),IPOS+2,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
        IF( IERR < 0 )THEN
          CALL ABOR1('TRGTOL : ERROR IN MPE_SEND')
        ENDIF
        ISENT(J)=ISENT(J)+IPOS

      ELSE

        IFLDS = 0
        DO JVAR=1,KVAR(ISENDSET)
          DO JFLD=KFIELD(1,JVAR,ISENDSET),KFIELD(2,JVAR,ISENDSET)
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
                PGLAT(JFLD,INDEX(IPOS)) = PGCOL(JK,IFLD,JBLK)
              ENDDO
            ENDDO
          ENDIF
        ENDDO
!$OMP END PARALLEL DO

        ISENT(J)=ISENDTOT(J)

      ENDIF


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
        CALL ABOR1('TRGTOL: ERROR IN MPE_PROBE WAIT=T')
      ENDIF
    ENDIF

  ENDIF

! A message should now be ready to be received

  J=MYPROC
  DO JLOOP=1,NPROC-1
    J=J+1
    IF(J > NPROC) THEN
      J=J-NPROC
    ENDIF
    IF( IRECVTOT(J)-IRCVD(J) > 0 )THEN
      CALL PE2SET(J,IPROCA,IPROCB,JPRTRNS,IROCV)
      IRECVSET = IPROCA

! There is data to receive, probe for a message

      IRECV=J
      LWAIT=.FALSE.

      IF(INRECV > 1) THEN
        CALL MPE_PROBE(NPRCIDS(IRECV),ITAG,0,LWAIT,LEXIST,IERR)
        IF( IERR < 0 )CALL ABOR1('TRGTOL: ERROR IN MPE_PROBE WAIT=F')
      ELSE
        LEXIST=.TRUE.
      ENDIF

! If a message exists, receive it, otherwise flag an outstanding receive

      IF( LEXIST )THEN

!*   receive message

        LDONE=.FALSE.

        CALL MPE_RECV(ZCOMBUFR(-1),ICOMBFLEN+2,MREALT,&
         &NPRCIDS(IRECV),ITAG,0,0,0,ILRECV,IRECVD,IRCVTG,IERR)
        IF( IERR < 0 ) CALL ABOR1('TRGTOL: ERROR IN MPE_RECV')

        IRECV_FLD_START=ZCOMBUFR(-1)
        IRECV_FLD_END  =ZCOMBUFR(0)


!*   store data in Fourier array

        ILEN = IRECVTOT(IRECV)/KLATFLDS
        DO JL=1,ILEN
          II = INDEX(INDOFF(IRECV)+JL)
          DO JFLD=IRECV_FLD_START,IRECV_FLD_END
            PGLAT(JFLD,II) = ZCOMBUFR(JL+(JFLD-IRECV_FLD_START)*ILEN)
          ENDDO
        ENDDO
        IPOS = ILEN*(IRECV_FLD_END-IRECV_FLD_START+1)
        IF (ILRECV /= IPOS+2) THEN
          WRITE(NULOUT,*) MYPROC,MYSETV,' receiving ',ILRECV,'expected',IPOS
          CALL ABOR1('TRGTOL: RECEIVED MESSAGE OF INCORRECT LENGTH')
        ENDIF
        IRCVD(J)=IRCVD(J)+IPOS
        INRECV = INRECV-1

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
    CALL ABOR1('TRGTOL: ERROR IN MPE_BARRIER')
  ENDIF
ENDIF


RETURN
END SUBROUTINE TRGTOL
