      SUBROUTINE TRGTOL(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,
     &                  KFIELD,KFLEN)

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
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NDGLL    ,NDGENL   ,NPROMA   ,NPROMAG  ,
     &            NGPBLKS
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,NLAGB    ,
     &            NPTRLS   ,MYSENDB  ,MYRECVB  ,MYSENDSETB,MYRECVSETB,
     &            NSTA     ,NONL     ,NGPSET   ,NFRSTLAT ,LSNDS    ,
     &            LRCVS    ,LSNDN    ,LRCVN    ,NSNDS    ,NSNDN    ,
     &            NPTRFLOFF,LSPLIT
      USE YOMTAG   , ONLY : MTAGGL
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMGEM   , ONLY : NGPTOT

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL,INTENT(OUT)   :: PGLAT(NPROMAG,KLATFLDS)
      REAL,INTENT(IN)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
      INTEGER,INTENT(IN) :: KFIELD(2,KFLEN,NPROCB), KVAR(NPROCB), KFLEN
      INTEGER,INTENT(IN) :: KLATFLDS,KCOLFLDS,KBUFLEN

      REAL ZBUF(NGPTOT)
      REAL ZCOMBUF(KBUFLEN)
!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------

      ITAG=MTAGGL
      IA = 0
      IOFFS = 0
      IOFFN = 0
      IF( NFRSTLAT(MYSETA) .LT. NPTRLS(MYSETA) ) IA=1
      IF( LRCVS ) IOFFS = NONL(NPTRFLOFF+     1,MYSETB)
      IF( LRCVN ) IOFFN = NONL(NPTRFLOFF+NDGENL,MYSETB)

!     send data to neighbouring sets
!     ------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
      IF( LRCVS )THEN
        ITAG1=MTAGGL+1
        DO JROCB=1,NPROCB
          IPOS = 0
          DO JVAR=1,KVAR(JROCB)
            DO JFLD=KFIELD(1,JVAR,JROCB),KFIELD(2,JVAR,JROCB)
              DO JK=1,IOFFS,NPROMA
                IBLOCK=(JK-1)/NPROMA+1
                IKEND=MIN(IOFFS,JK+NPROMA-1)
                DO JK1=JK,IKEND
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS) = PGCOL(JK1-JK+1,JFLD,IBLOCK)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          ISEND=(JROCB-1)*NPROCA+MYSETA-1
          CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG1,
     &                  0,0,0,IERR)
          IF( IERR.LT.0 ) CALL ABOR1(' TRGTOL : ERROR IN MPE_SEND')
        ENDDO
      ENDIF

      IF( LRCVN )THEN
        ITAG1=MTAGGL+2
        ISTRT=NGPTOT-IOFFN+1
        ISTRT1=((ISTRT-1)/NPROMA)*NPROMA+1
        DO JROCB=1,NPROCB
          IPOS = 0
          DO JVAR=1,KVAR(JROCB)
            DO JFLD=KFIELD(1,JVAR,JROCB),KFIELD(2,JVAR,JROCB)
              DO JK=ISTRT1,NGPTOT,NPROMA
                IBLOCK=(JK-1)/NPROMA+1
                IKEND=MIN(NGPTOT,JK+NPROMA-1)
                ICOUNT=0
                IKBEG = MAX(ISTRT,JK)
                IF (ISTRT .GT. JK) ICOUNT = ISTRT - JK
                DO JK1=IKBEG,IKEND
                  ICOUNT=ICOUNT+1
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS) = PGCOL(ICOUNT,JFLD,IBLOCK)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          ISEND=(JROCB-1)*NPROCA+MYSETA+1
          CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG1,
     &                  0,0,0,IERR)
        ENDDO
      ENDIF
      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(5)=TIMCOM(5)+ZCLOCK2-ZCLOCK

!     Transpose data used on local processor
!     --------------------------------------

      JFLDL=0
      DO JVAR=1,KVAR(MYSETB)
        DO JFLD=KFIELD(1,JVAR,MYSETB),KFIELD(2,JVAR,MYSETB)
          ILPOS=0
          DO JK=1,NGPTOT-IOFFN,NPROMA
            IBLOCK=(JK-1)/NPROMA+1
            IKEND=MIN(NGPTOT-IOFFN,JK+NPROMA-1)
            ICOUNT=0
            IKBEG = MAX(IOFFS+1,JK)
            IF (IOFFS+1 .GT. JK) ICOUNT=IOFFS+1-JK
            DO JK1=IKBEG,IKEND
              ILPOS=ILPOS+1
              ICOUNT=ICOUNT+1
              ZBUF(JK1)=PGCOL(ICOUNT,JFLD,IBLOCK)
            ENDDO
          ENDDO
          ILPOS=IOFFS
          JFLDL=JFLDL+1
          DO JGL=1,NDGLL
            DO JL=NSTA(NPTRFLOFF+JGL+IA,MYSETB)+NSTABUF(JGL),
     &            NSTA(NPTRFLOFF+JGL+IA,MYSETB)+NSTABUF(JGL)+
     &            NONL(NPTRFLOFF+JGL+IA,MYSETB)-1
              ILPOS=ILPOS+1
              PGLAT(JL,JFLDL)=ZBUF(ILPOS)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!     receive data from neighbouring sets
!     -----------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
      IF( LSNDS )THEN
        ITAG1=MTAGGL+2
        DO JSNDS=1,NSNDS
          CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,-1,ITAG1,0,0,
     &       0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 ) CALL ABOR1('TRGTOL : ERROR IN MPE_RECV')
          IRECV = ILOGIDS(IRCVID,NPROC,MYSETA-1,NPROCA)
          JROCB = (IRECV-1)/NPROCA+1
          IPOS = 0
          DO JFLD=1,KLATFLDS
            DO JL=NSTA(NPTRFLOFF,JROCB)+NSTABUF(1),
     &            NSTA(NPTRFLOFF,JROCB)+NSTABUF(1)+
     &            NONL(NPTRFLOFF,JROCB)-1
              IPOS=IPOS+1
              PGLAT(JL,JFLD) = ZCOMBUF(IPOS)
            ENDDO
          ENDDO
          IF( ILRECV.NE.IPOS )THEN
            CALL ABOR1('TRGTOL: RECEIVED MESSAGE NOT CORRECT LENGTH')
          ENDIF
        ENDDO
      ENDIF

      IF( LSNDN )THEN
        ITAG1=MTAGGL+1
        DO JSNDN=1,NSNDN
          CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,-1,ITAG1,0,0,
     &       0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 ) CALL ABOR1('TRGTOL : ERROR IN MPE_RECV')
          IRECV=ILOGIDS(IRCVID,NPROC,MYSETA+1,NPROCA)
          JROCB=(IRECV-1)/NPROCA+1
          IPOS=0
          DO JFLD=1,KLATFLDS
            DO JL=NSTA(NPTRFLOFF+NDGENL+1,JROCB)+NSTABUF(NDGLL),
     &            NSTA(NPTRFLOFF+NDGENL+1,JROCB)+NSTABUF(NDGLL)+
     &            NONL(NPTRFLOFF+NDGENL+1,JROCB)-1
              IPOS=IPOS+1
              PGLAT(JL,JFLD)=ZCOMBUF(IPOS)
            ENDDO
          ENDDO
          IF( ILRECV.NE.IPOS )THEN
            WRITE(6,*) MYSETB,' receiving ',ILRECV,'expected',IPOS
            CALL ABOR1('TRGTOL: RECEIVED MESSAGE NOT CORRECT LENGTH')
          ENDIF
        ENDDO
      ENDIF

!*   Transpose data among NPROCB processors
!    --------------------------------------

      DO JROCB=1,NPROCB-1+NLAGB

        IF( JROCB .LT. NPROCB .AND. NGPSET(MYSETB) .GT. 0 )THEN
          ISENDSET = MYSENDSETB(JROCB)
          ISEND = MYSENDB(JROCB)
          IPOS=0
          DO JVAR=1,KVAR(ISENDSET)
            DO JFLD=KFIELD(1,JVAR,ISENDSET),KFIELD(2,JVAR,ISENDSET)
              DO JK=1,NGPTOT-IOFFN,NPROMA
                IBLOCK=(JK-1)/NPROMA+1
                IKBEG = MAX(IOFFS+1,JK)
                IKEND=MIN(NGPTOT-IOFFN,JK+NPROMA-1)
                ICOUNT=0
                IF( IOFFS+1 .GT. JK ) ICOUNT=IOFFS+1-JK
                DO JK1=IKBEG,IKEND
                  IPOS=IPOS+1
                  ICOUNT=ICOUNT+1
                  ZCOMBUF(IPOS)=PGCOL(ICOUNT,JFLD,IBLOCK)
                ENDDO
              ENDDO
            ENDDO
          ENDDO

          IF( IPOS.GT.0 )THEN
            IF( IPOS.GT.KBUFLEN )
     &        CALL ABOR1('TRGTOL: MESSAGE LONGER THAN KBUFLEN')
            CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG,
     &                    0,0,0,IERR)
          ENDIF
        ENDIF

        IF( JROCB .GT. NLAGB )THEN

          IRECV  = MYRECVB(JROCB-NLAGB)
          IRECVSET = MYRECVSETB(JROCB-NLAGB)
          ILRECV = 0
          IF( NGPSET(IRECVSET).GT.0 .AND. KLATFLDS.GT.0 )THEN

!*   receive message (if not empty)

            CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),ITAG,
     &                    0,0,0,ILRECV,IRECVD,IRCVTG,IERR)
            IF( IERR.LT.0 ) CALL ABOR1('TRGTOL: ERROR IN MPE_RECV')

!*   store data in Fourier array

            IPOS=0
            DO JFLD=1,KLATFLDS
              DO JGL=1,NDGLL
                DO JL=NSTA(NPTRFLOFF+JGL+IA,IRECVSET)+NSTABUF(JGL),
     &                NSTA(NPTRFLOFF+JGL+IA,IRECVSET)+NSTABUF(JGL)+
     &                NONL(NPTRFLOFF+JGL+IA,IRECVSET)-1
                  IPOS=IPOS+1
                  PGLAT(JL,JFLD)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO
            ENDDO
            IF( ILRECV.NE.IPOS )THEN
              WRITE(6,*) MYSETB,' receiving ',ILRECV,'expected',IPOS
              CALL ABOR1('TRGTOL: RECEIVED MESSAGE NOT CORRECT LENGTH')
            ENDIF
          ENDIF

        ENDIF

      ENDDO


! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1.AND.(LSPLIT.OR.NPROCB.GT.1))THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('TRGTOL: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(5)=TIMCOM(5)+ZCLOCK2-ZCLOCK

      RETURN
      END SUBROUTINE TRGTOL
