      SUBROUTINE TRLTOG(PGLAT,PGCOL,KLATFLDS,KCOLFLDS,KBUFLEN,KVAR,
     &                  KFIELD,KFLEN)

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
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NDGLL    ,NDGENL   ,NPROMA   ,NPROMAG  ,
     &            NGPBLKS
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETA   ,MYSETB   ,
     &            NLAGB    ,NPTRLS   ,MYSENDB  ,MYRECVB  ,MYSENDSETB,
     &            MYRECVSETB,NSTA     ,NONL     ,NGPSET   ,NFRSTLAT ,
     &            LSNDS    ,LRCVS    ,LSNDN    ,LRCVN    ,NPTRFLOFF ,
     &            LSPLIT
      USE YOMTAG   , ONLY : MTAGLG
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMSC2   , ONLY : NSTABUF

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL,INTENT(IN)     :: PGLAT(NPROMAG,KLATFLDS)
      REAL,INTENT(OUT)    :: PGCOL(NPROMA,KCOLFLDS,NGPBLKS)
      INTEGER,INTENT(IN)  :: KLATFLDS,KCOLFLDS,KBUFLEN,KFLEN
      INTEGER,INTENT(IN)  :: KFIELD(2,KFLEN,NPROCB), KVAR(NPROCB)

      REAL ZBUF(NGPTOT)
      REAL ZCOMBUF(KBUFLEN)
!     ------------------------------------------------------------------

!*       0.    Some initializations
!              --------------------
      ITAG=MTAGLG
      IA = 0
      IOFF = 0
      JOFF = 0
      IF( NFRSTLAT(MYSETA) .LT. NPTRLS(MYSETA) ) IA=1
      IF( LRCVS ) IOFF = NONL(NPTRFLOFF+     1,MYSETB)
      IF( LRCVN ) JOFF = NONL(NPTRFLOFF+NDGENL,MYSETB)

!     send data to neighbouring sets
!     ------------------------------
      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
      IF( LSNDS )THEN
        ITAG1=MTAGLG+1
        DO JROCB=1,NPROCB
          IF( NONL(NPTRFLOFF,JROCB) .NE. 0 ) THEN
            IPOS = 0
            DO JFLD=1,KLATFLDS
              DO JL=NSTA(NPTRFLOFF,JROCB)+NSTABUF(1),
     &              NSTA(NPTRFLOFF,JROCB)+NSTABUF(1)+
     &              NONL(NPTRFLOFF,JROCB)-1
                IPOS = IPOS + 1
                ZCOMBUF(IPOS) = PGLAT(JL,JFLD)
              ENDDO
            ENDDO
            ISEND = (JROCB-1) * NPROCA + MYSETA - 1
            CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG1,
     &                    0,0,0,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_SEND')
          ENDIF
        ENDDO
      ENDIF

      IF( LSNDN )THEN
        ITAG1=MTAGLG+2
        DO JROCB=1,NPROCB
          IF( NONL(NPTRFLOFF+NDGENL+1,JROCB) .NE. 0 ) THEN
            IPOS = 0
            DO JFLD=1,KLATFLDS
              DO JL=NSTA(NPTRFLOFF+NDGENL+1,JROCB)+NSTABUF(NDGLL),
     &              NSTA(NPTRFLOFF+NDGENL+1,JROCB)+NSTABUF(NDGLL)+
     &              NONL(NPTRFLOFF+NDGENL+1,JROCB)-1
                IPOS = IPOS + 1
                ZCOMBUF(IPOS) = PGLAT(JL,JFLD)
              ENDDO
            ENDDO
            ISEND = (JROCB-1) * NPROCA + MYSETA + 1
            CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG1,
     &                    0,0,0,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_SEND')
          ENDIF
        ENDDO
      ENDIF
      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(4) = TIMCOM(4) + ZCLOCK2 - ZCLOCK

!     Transpose data used on local processor
!     --------------------------------------

      IFLDL=0
      DO JVAR=1,KVAR(MYSETB)
        DO JFLD=KFIELD(1,JVAR,MYSETB),KFIELD(2,JVAR,MYSETB)
          ILPOS=IOFF
          IFLDL=IFLDL+1
          DO JGL=1,NDGLL
            DO JL=NSTA(NPTRFLOFF+JGL+IA,MYSETB)+NSTABUF(JGL),
     &            NSTA(NPTRFLOFF+JGL+IA,MYSETB)+NSTABUF(JGL)+
     &            NONL(NPTRFLOFF+JGL+IA,MYSETB)-1
              ILPOS=ILPOS+1
              ZBUF(ILPOS)=PGLAT(JL,IFLDL)
            ENDDO
          ENDDO
          DO JK=1,NGPTOT-JOFF,NPROMA
            IBLOCK=(JK-1)/NPROMA+1
            IKBEG = MAX(IOFF+1,JK)
            IKEND=MIN(NGPTOT-JOFF,JK+NPROMA-1)
            ICOUNT=0
            IF (IOFF+1 .GT. JK) ICOUNT = IOFF + 1 - JK
            DO JK1=IKBEG,IKEND
              ICOUNT=ICOUNT+1
              PGCOL(ICOUNT,JFLD,IBLOCK)=ZBUF(JK1)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!     receive data from neighbouring sets
!     -----------------------------------
      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)
      IF( LRCVS )THEN
        ITAG1=MTAGLG+2
        DO J=1,NPROCB
          CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,-1,ITAG1,0,0,
     &                  0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_RECV')
          IRECV = ILOGIDS(IRCVID,NPROC,MYSETA-1,NPROCA)
          IPROCB = (IRECV-1) / NPROCA + 1
          IPOS = 0
          DO JVAR=1,KVAR(IPROCB)
            DO JFLD=KFIELD(1,JVAR,IPROCB),KFIELD(2,JVAR,IPROCB)
              DO JK=1,IOFF,NPROMA
                IBLOCK=(JK-1)/NPROMA+1
                DO JK1=JK,MIN(IOFF,JK+NPROMA-1)
                  IPOS = IPOS + 1
                  PGCOL(JK1-JK+1,JFLD,IBLOCK)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          IF( ILRECV.NE.IPOS )THEN
            WRITE(6,*) MYPROC,' receiving ',ILRECV,'expected ',IPOS
            CALL ABOR1('TRLTOG: RECEIVED MESSAGE NOT CORRECT LENGTH')
          ENDIF
        ENDDO
      ENDIF

      IF( LRCVN )THEN
        ITAG1=MTAGLG+1
        ISTRT = NGPTOT - JOFF + 1
        ISTRT1 = ((ISTRT-1) / NPROMA) * NPROMA + 1
        DO J=1,NPROCB
          CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,-1,ITAG1,0,0,
     &                  0,ILRECV,IRCVID,IRCVTG,IERR)
          IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_RECV')
          IRECV = ILOGIDS(IRCVID,NPROC,MYSETA+1,NPROCA)
          IPROCB = (IRECV-1) / NPROCA + 1
          IPOS = 0
          DO JVAR=1,KVAR(IPROCB)
            DO JFLD=KFIELD(1,JVAR,IPROCB),KFIELD(2,JVAR,IPROCB)
              DO JK=ISTRT1,NGPTOT,NPROMA
                IBLOCK=(JK-1)/NPROMA+1
                IKBEG = MAX(ISTRT,JK)
                IKEND=MIN(NGPTOT,JK+NPROMA-1)
                ICOUNT=0
                IF (ISTRT .GT. JK) ICOUNT = ISTRT - JK
                DO JK1=IKBEG,IKEND
                  ICOUNT = ICOUNT + 1
                  IPOS = IPOS + 1
                  PGCOL(ICOUNT,JFLD,IBLOCK)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          IF( ILRECV.NE.IPOS )THEN
            WRITE(6,*) MYPROC,' receiving ',ILRECV,'expected ',IPOS
            CALL ABOR1('TRLTOG: RECEIVED MESSAGE NOT CORRECT LENGTH')
          ENDIF
        ENDDO
      ENDIF

      DO JROCB=1,NPROCB-1+NLAGB

!*   copy data to be sent into ZCOMBUF


        IF( JROCB .LT. NPROCB )THEN
          ISEND = MYSENDB(JROCB)
          ISENDSET = MYSENDSETB(JROCB)
          IF( NGPSET(ISENDSET) .GT. 0 )THEN

            IPOS=0
            DO JFLD=1,KLATFLDS
              DO JGL=1,NDGLL
                DO JL=NSTA(NPTRFLOFF+JGL+IA,ISENDSET)+NSTABUF(JGL),
     &                NSTA(NPTRFLOFF+JGL+IA,ISENDSET)+NSTABUF(JGL)+
     &              NONL(NPTRFLOFF+JGL+IA,ISENDSET)-1
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PGLAT(JL,JFLD)
                ENDDO
              ENDDO
            ENDDO

            IF( IPOS.GT.0 )THEN
              IF( IPOS.GT.KBUFLEN )
     &          CALL ABOR1('TRLTOG: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),ITAG,
     &                      0,0,0,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_SEND')
            ENDIF

          ENDIF
        ENDIF

        IF( JROCB .GT. NLAGB .AND. NGPSET(MYSETB) .GT. 0 )THEN

          IRECV  = MYRECVB(JROCB-NLAGB)
          IRECVSET = MYRECVSETB(JROCB-NLAGB)
          ILRECV = 0

          IFLD = 0
          DO JVAR=1,KVAR(IRECVSET)
            IFLD=IFLD+KFIELD(2,JVAR,IRECVSET)-KFIELD(1,JVAR,IRECVSET)+1
          ENDDO

          IF( IFLD.GT.0 )THEN

!*   receive message (if not empty)

            CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),ITAG,
     &                    0,0,0,ILRECV,IRECVD,IRCVTG,IERR)
            IF( IERR.LT.0 ) CALL ABOR1(' TRLTOG : ERROR IN MPE_RECV')

!*   copy data from buffer to spectral arrays

            IPOS=0
            DO JVAR=1,KVAR(IRECVSET)
              DO JFLD=KFIELD(1,JVAR,IRECVSET),KFIELD(2,JVAR,IRECVSET)
                DO JK=1,NGPTOT-JOFF,NPROMA
                  IBLOCK=(JK-1)/NPROMA+1
                  IKBEG = MAX(IOFF+1,JK)
                  IKEND=MIN(NGPTOT-JOFF,JK+NPROMA-1)
                  ICOUNT=0
                  IF (IOFF+1 .GT. JK) ICOUNT = IOFF + 1 - JK
                  DO JK1=IKBEG,IKEND
                    IPOS=IPOS+1
                    ICOUNT = ICOUNT + 1
                    PGCOL(ICOUNT,JFLD,IBLOCK)=ZCOMBUF(IPOS)
                  ENDDO
                ENDDO
              ENDDO
            ENDDO

            IF( ILRECV.NE.IPOS )THEN
              WRITE(6,*) MYPROC,' receiving ',ILRECV,'expected ',IPOS
              CALL ABOR1('TRLTOG: RECEIVED MESSAGE NOT CORRECT LENGTH')
            ENDIF

          ENDIF

        ENDIF

      ENDDO


! Perform barrier synchronisation to guarantee all processors have
! completed communication

      IF( NPROC.GT.1.AND.(LSPLIT.OR.NPROCB.GT.1))THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1('TRLTOG: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
      TIMCOM(4) = TIMCOM(4) + ZCLOCK2 - ZCLOCK

      RETURN
      END SUBROUTINE TRLTOG
