      SUBROUTINE SUESTAONL(KMEDIAP,KRESTM)

!**** *SUESTAONL * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Initialize nsta and nonl in yommp.
!           Calculation of distribution of grid points to processors :
!           Splitting of grid in b direction

!**   Interface.
!     ----------
!        *CALL* *SUESTAONL *

!        Explicit arguments : KMEDIAP - mean number of grid points per PE
!        -------------------- KRESTM  - number of PEs with one extra point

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
!        Original : 95-10-01
!        Modified : J.Boutahar 98-07-06 Phasing with Cy19 of Arpege
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,LAPPLE   ,LSPLIT   ,MYSETA   ,
     &            MYSETB   ,NSTA     ,NONL     ,NPTRFRSTLAT,NFRSTLAT ,
     &            NLSTLAT  ,NFRSTLOFF,NAPLAT   ,NPTRFLOFF
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGEN    ,NDGENL   ,
     &            NDLON    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,NHTYP    ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,TEQREF   ,RNLGINC
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LRPOLE   ,
     &            LELAM    ,LMESSP   ,LOUTPUT  ,LMPDIAG
      USE YOMTAG   , ONLY : MTAGPART
      USE YOMMPI   , ONLY : MINTET

      IMPLICIT LOGICAL (L)
#include "namgem.h"

      INTEGER IXPTLAT(NDGEN), ILSTPTLAT(NDGEN), INTOTRE(NPROCB)
      INTEGER ICHK(NDLON,NDGLG), ICOMBUF(NDGLG*NPROCB*2)

!      -----------------------------------------------------------------
      IDWIDE=(NDGLG-NDGSAG+1)/2
      IBUFLEN=(NDGLG-NDGSAG+1)*NPROCB*2
      IF (NDGSAG.LE.0) THEN
        I1 = MAX(NFRSTLAT(MYSETA)-NFRSTLOFF,     1-IDWIDE)
        I2 = MIN(NLSTLAT (MYSETA)-NFRSTLOFF,NDGENL+IDWIDE)
      ELSE
        I1 = MAX(   1,NFRSTLAT(MYSETA)-NFRSTLOFF)
        I2 = MIN((NDGLG-NDGSAG+1),NLSTLAT (MYSETA)-NFRSTLOFF)
      ENDIF

      ILEN = NLSTLAT(MYSETA) - NFRSTLAT(MYSETA)+1
      IGPTPRSETS = 0
      DO JGL=1,NFRSTLAT(MYSETA)-1
        IGPTPRSETS = IGPTPRSETS+NLOENG(JGL)
      ENDDO

      IGPTOT = 0
      DO JGL=1,NDGLG
        IGPTOT = IGPTOT+NLOENG(JGL)
      ENDDO

      IF (LSPLIT) THEN
        IF (LELAM) THEN
          IF (MYSETA.LE.KRESTM.AND.KRESTM.NE.0) THEN
            IF (MYSETA.NE.NPROCA) THEN
              IGPTS = KMEDIAP+1
            ELSE
              IGPTS = IGPTOT-((KMEDIAP+1)*(MYSETA-1))
            ENDIF
            IGPTA = (KMEDIAP+1)*(MYSETA-1)
          ELSE
            IF (MYSETA.NE.NPROCA) THEN
              IGPTS = KMEDIAP
              IGPTA = (KMEDIAP+1)*KRESTM+KMEDIAP*(MYSETA-KRESTM-1)
            ELSE
              IGPTS = IGPTOT-((KMEDIAP+1)*KRESTM+
     &         KMEDIAP*(NPROCA-KRESTM-1))
              IGPTA = (KMEDIAP+1)*KRESTM+KMEDIAP*(NPROCA-KRESTM-1)
            ENDIF
          ENDIF

        ELSE

          IF (MYSETA.LE.KRESTM.OR.KRESTM.EQ.0) THEN 
            IGPTS = KMEDIAP
            IGPTA = KMEDIAP*(MYSETA-1)
          ELSE
            IGPTS = KMEDIAP-1
            IGPTA = KMEDIAP*KRESTM+IGPTS*(MYSETA-1-KRESTM)
          ENDIF
        ENDIF
      ELSE
        IGPTA = IGPTPRSETS
        IGPTS = 0
        DO JGL=NFRSTLAT(MYSETA),NLSTLAT(MYSETA)
          IGPTS = IGPTS+NLOENG(JGL)
        ENDDO
      ENDIF
      IGPTSP = IGPTS/NPROCB
      IREST = IGPTS-NPROCB*IGPTSP
      IXPTLAT(1) = IGPTA-IGPTPRSETS+1
      ILSTPTLAT(1) = NLOENG(NFRSTLAT(MYSETA))
      INPLAT = NLOENG(NFRSTLAT(MYSETA))-IXPTLAT(1)+1
      DO JGL=2,ILEN
        IXPTLAT(JGL) = 1
        ILSTPTLAT(JGL) =  NLOENG(NFRSTLAT(MYSETA)+JGL-1)
        INPLAT = INPLAT+NLOENG(NFRSTLAT(MYSETA)+JGL-1)
      ENDDO
      ILSTPTLAT(ILEN) = NLOENG(NLSTLAT(MYSETA))-INPLAT+IGPTS

      DO JB=1,NPROCB
        DO JGL=1,NDGLG+NPROCA-1
          NSTA(JGL,JB)=0
          NONL(JGL,JB)=0
        ENDDO
      ENDDO

      IF (.NOT.LAPPLE) THEN

!  orange pealing grid point decomposition
!  ---------------------------------------
        LLALLAT=(NPROCA.EQ.1)
        DO JB=1,NPROCB

          IF (JB.LE.IREST) THEN
            IPTSRE = IGPTSP+1
          ELSE
            IPTSRE = IGPTSP
          ENDIF

          IPART=0
          DO JNPTSRE=1,IPTSRE
            ZLAT = 1.0
            ZLAT1 = 1.0
            DO JGL=1,ILEN
              IF (IXPTLAT(JGL) .LE. ILSTPTLAT(JGL)) THEN
                ZLAT1 = REAL(IXPTLAT(JGL)-1)/
     &                  REAL(NLOENG(NFRSTLAT(MYSETA)+JGL-1))
                IF (NFRSTLAT(MYSETA)+JGL-1.LE.NAPLAT .AND.
     &              (IPART.NE.2.OR.LLALLAT)) THEN
                  ZLAT=MIN(ZLAT1,ZLAT)
                  INXLAT=JGL
                  IPART=1
                  GOTO 722
                ELSEIF (NFRSTLAT(MYSETA)+JGL-1.GT.NDGLG-NAPLAT .AND.
     &                  (IPART.NE.1.OR.LLALLAT)) THEN
                  ZLAT=MIN(ZLAT1,ZLAT)
                  INXLAT=JGL
                  IPART=2
                  GOTO 722
                ELSEIF (ZLAT1.LT.ZLAT) THEN
                  ZLAT = ZLAT1
                  INXLAT = JGL
                ENDIF
              ENDIF
            ENDDO
  722       CONTINUE
            IF (INXLAT.GE.I1.AND.INXLAT.LE.I2) THEN
              IF (NSTA(NPTRFLOFF+INXLAT,JB).EQ.0) THEN
                NSTA(NPTRFLOFF+INXLAT,JB) = IXPTLAT(INXLAT)
              ENDIF
              NONL(NPTRFLOFF+INXLAT,JB)=
     &          NONL(NPTRFLOFF+INXLAT,JB)+1
            ENDIF
            IXPTLAT(INXLAT) = IXPTLAT(INXLAT)+1
          ENDDO

        ENDDO

      ELSE

!  apple pealing grid point decomposition
!  --------------------------------------
        DO JB=1,NPROCB
          IF (JB.LE.IREST) THEN
            INTOTRE(JB)=IGPTSP+1
          ELSE
            INTOTRE(JB)=IGPTSP 
          ENDIF
        ENDDO

        IPSTA = IXPTLAT(1)
        IF (1.GE.I1.AND.1.LE.I2) THEN
          NSTA(NPTRFLOFF+1,1)=IXPTLAT(1)
        ENDIF
        IBS=1
        DO JGL=1,ILEN
 753      IB = IBS
          IPONL = MIN(NLOENG(NFRSTLAT(MYSETA)+JGL-1)-IPSTA+1,
     &                INTOTRE(IBS))
          IF (JGL.GE.I1.AND.JGL.LE.I2) THEN
            NONL(NPTRFLOFF+JGL,IB)=IPONL
          ENDIF
          INTOTRE(IBS)=INTOTRE(IBS)-IPONL
          IF (INTOTRE(IBS).EQ.0) THEN
            IF (JGL.EQ.ILEN.AND.IBS.EQ.NPROCB)  GO TO 755
            IF (IPSTA+IPONL-1.EQ.NLOENG(NFRSTLAT(MYSETA)+JGL-1)) THEN
              IPSTA = 1
              IF (JGL+1.GE.I1.AND.JGL+1.LE.I2) THEN
                NSTA(NPTRFLOFF+JGL+1,IB+1)=1
              ENDIF
              IBS=IBS+1
            ELSE
              IPSTA = IPSTA+IPONL
              IF (JGL.GE.I1.AND.JGL.LE.I2) THEN
                NSTA(NPTRFLOFF+JGL,IB+1)= IPSTA
              ENDIF
              IBS=IBS+1
              GOTO 753
            ENDIF
          ELSE
            IPSTA = 1
            IF (JGL+1.GE.I1.AND.JGL+1.LE.I2) THEN
              NSTA(NPTRFLOFF+JGL+1,IB)=1
            ENDIF
          ENDIF
        ENDDO
 755    CONTINUE

      ENDIF

! Exchange local partitioning info to produce global view
! Only set A masters (i.e. mysetb=1) need to send to all

      IF( MYSETB.EQ.1 )THEN
        IPOS=0
        DO JB=1,NPROCB
          DO JGL=1,NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1
            IPOS=IPOS+1
            ICOMBUF(IPOS)=NSTA(NPTRFLOFF+JGL,JB)
            IPOS=IPOS+1
            ICOMBUF(IPOS)=NONL(NPTRFLOFF+JGL,JB)
          ENDDO
        ENDDO
        IF( IPOS.GT.IBUFLEN )THEN
          CALL ABOR1(' SUMP: SEND BUFFER TOO SMALL FOR GLOBAL INFO')
        ENDIF
        IF( NPROC.GT.1 )THEN
          ILSEND=IPOS
          DO JB=1,NPROCB
            DO JA=1,NPROCA
              ISEND=(JB-1)*NPROCA+JA
              ITAG=MTAGPART+ISEND
              CALL MPE_SEND(ICOMBUF,ILSEND,MINTET,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF (IERR.LT.0) THEN
                CALL ABOR1(' SUMP: ERROR IN MPE_SEND GLOBAL INFO')
              ENDIF
            ENDDO
          ENDDO
        ENDIF
      ENDIF
      DO JA=1,NPROCA
        IF( NPROC.GT.1 )THEN
          ILEN=(NLSTLAT(JA)-NFRSTLAT(JA)+1)*NPROCB*2
          IRECV=JA
          ITAG=MTAGPART+(MYSETB-1)*NPROCA+MYSETA
          CALL MPE_RECV(ICOMBUF,ILEN,MINTET,NPRCIDS(IRECV),
     &                  ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
            CALL ABOR1(' SUMP: ERROR IN MPE_RECV GLOBAL INFO')
          ENDIF
        ENDIF
        IGL1 = NFRSTLAT(JA)
        IGL2 = NLSTLAT(JA)
        IPOS=0
        DO JB=1,NPROCB
          DO JGL=IGL1,IGL2
            IGL=NPTRFRSTLAT(JA)+JGL-IGL1
            IPOS=IPOS+1
            NSTA(IGL,JB)=ICOMBUF(IPOS)
            IPOS=IPOS+1
            NONL(IGL,JB)=ICOMBUF(IPOS)
          ENDDO
        ENDDO
      ENDDO

! Confirm consistency of global partitioning, specifically testing for
! multiple assignments of same grid point and unassigned grid points

      LLABORT=.FALSE.
      DO JGL=1,NDGLG
        DO JL=1,NLOENG(JGL)
          ICHK(JL,JGL)=1
        ENDDO
      ENDDO
      DO JA=1,NPROCA
        IGLOFF=NPTRFRSTLAT(JA)
        DO JB=1,NPROCB
          IGL1 = NFRSTLAT(JA)
          IGL2 = NLSTLAT(JA)
          DO JGL=IGL1,IGL2
            IGL=IGLOFF+JGL-IGL1
            DO JL=NSTA(IGL,JB),NSTA(IGL,JB)+NONL(IGL,JB)-1
              IF( ICHK(JL,JGL).NE.1 )THEN
                WRITE(nulout,'(" SUMP : seta=",i4," setb=",i4,
     &            " row=",I4," sta=",I4," INVALID GRID POINT")')
     &            JA,JB,JGL,JL
                WRITE(0     ,'(" SUMP : seta=",i4," setb=",i4,
     &            " ROW=",I4," sta=",I4," INVALID GRID POINT")')
     &            JA,JB,JGL,JL
                LLABORT=.TRUE.
              ENDIF
              ICHK(JL,JGL)=2
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      DO JGL=1,NDGLG
        DO JL=1,NLOENG(JGL)
          IF( ICHK(JL,JGL).NE.2 )THEN
            WRITE(nulout,'(" SUMP : row=",i4," sta=",i4,
     &        " GRID POINT NOT ASSIGNED")') JGL,JL
            LLABORT=.TRUE.
          ENDIF
        ENDDO
      ENDDO
      IF( LLABORT )THEN
        WRITE(nulout,'(" SUMP : inconsistent partitioning")')
        WRITE(0     ,'(" SUMP : inconsistent partitioning")')
        CALL ABOR1(' SUMP: inconsistent partitioning')
      ENDIF

      IF (.NOT.LMESSP.AND.NDGSAG.LE.0) THEN
        IDGSUR=1-NDGSAG
        IF (LRPOLE) THEN
          IF (NPROMA.GE.(NDLON+3)) THEN
            NSTA(0,1)=1
            NONL(0,1)=NLOENG(0)
            NSTA(NDGLG+1,1)=1
            NONL(NDGLG+1,1)=NLOENG(NDGLG)
          ELSE
            CALL ABOR1(' SUESTAONL: pole value not yet defined')
          ENDIF
          DO JS=2,IDGSUR
            NONL(1-JS,1)=NONL(JS-1,1)
            NSTA(1-JS,1)=NSTA(JS-1,1)
            NONL(NDGLG+JS,1)=NONL(NDGLG+2-JS,1)
            NSTA(NDGLG+JS,1)=NSTA(NDGLG+2-JS,1)
          ENDDO
        ELSE
          DO JS=1,IDGSUR
            NONL(1-JS,1)=NONL(JS,1)
            NSTA(1-JS,1)=NSTA(JS,1)
            NONL(NDGLG+JS,1)=NONL(NDGLG+1-JS,1)
            NSTA(NDGLG+JS,1)=NSTA(NDGLG+1-JS,1)
          ENDDO
        ENDIF
      ENDIF

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(UNIT=NULOUT,FMT='('' OUTPUT FROM ROUTINE SUESTAONL '')')
        WRITE(UNIT=NULOUT,FMT='('' '')')
        WRITE(UNIT=NULOUT,FMT='('' PARTITIONING INFORMATION '')')
        WRITE(UNIT=NULOUT,FMT='('' '')')
        IPROCB=MIN(32,NPROCB)
        WRITE(UNIT=NULOUT,FMT='(17X," SETB=",32(1X,I3))')
     &      (JB,JB=1,IPROCB)
        DO JA=1,NPROCA
          WRITE(UNIT=NULOUT,FMT='('' '')')
          IGLOFF=NPTRFRSTLAT(JA)
          IGL1=NFRSTLAT(JA)
          IGL2=NLSTLAT(JA)
          DO JGL=IGL1,IGL2
            IGL=IGLOFF+JGL-IGL1
            WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NSTA=",
     &          32(1X,I3))') JA,JGL,(NSTA(IGL,JB),JB=1,IPROCB)
            WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NONL=",
     &          32(1X,I3))') JA,JGL,(NONL(IGL,JB),JB=1,IPROCB)
            WRITE(UNIT=NULOUT,FMT='('' '')')
          ENDDO
          WRITE(UNIT=NULOUT,FMT='('' '')')
        ENDDO
        WRITE(UNIT=NULOUT,FMT='('' '')')
        WRITE(UNIT=NULOUT,FMT='('' '')')
      ENDIF

      RETURN
      END SUBROUTINE SUESTAONL
