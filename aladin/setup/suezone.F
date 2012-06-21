      SUBROUTINE SUEZONE

!**** *SUEZONE * - Routine to initialize parallel environment

!     Purpose.
!     --------
!           Calculation of ALADIN's zone's parameters
!           Calculation of distribution of grid points to processors :
!           Splitting of grid in b direction

!**   Interface.
!     ----------
!        *CALL* *SUEZONE *

!        Explicit arguments : 
!        --------------------

!        Implicit arguments :
!        --------------------


!     Method.
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        METEO-FRANCE Research Department documentation of the ALADIN

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-12-01
!        Modified : 98-12-08 C.Fischer Phasing with CY20
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT  ,NPTRFLOFF
      USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGLG    ,
     &            NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,
     &            NPROMA   ,NDGUNL   ,NDGUXL   ,NDLUNG   ,NDLUXG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NSTTYP   ,NHTYP    ,NGPTOTA  ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,RNLGINC
      USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,LMESSP   ,LOUTPUT  ,
     &            LMPDIAG
      USE YOMLEG   , ONLY : RMU

      IMPLICIT LOGICAL (L)
#include "namgem.h"

!     Declarations

!      -----------------------------------------------------------------
!     Extension  to the E ZONE

      IF (LMESSP) THEN

        DO JB=1,NPRGPEW
          DO JGL=NDGSAG,NDGLG+NPRGPNS-1
            NDLUNL(JGL,JB)   = 0
            NDLUXL(JGL,JB)   = 0
          ENDDO
        ENDDO

        DO K=1,NPRGPEW
          DO JGL=1,NDGENG+NPRGPNS-1
            IF (NSTA(JGL,K).NE.-1) THEN
              IF (NSTA(JGL,K).LE.NDLUNG) THEN
                NDLUNL(JGL,K)=NDLUNG
              ELSEIF (NSTA(JGL,K).LT.NDLUXG) THEN
                NDLUNL(JGL,K)=NSTA(JGL,K)
              ELSE
                NDLUNL(JGL,K)=0
              ENDIF

              IF (NSTA(JGL,K)+NONL(JGL,K).GT.NDLUXG) THEN
                NDLUXL(JGL,K)=NDLUXG
              ELSEIF (NSTA(JGL,K)+NONL(JGL,K).GT.NDLUNG) THEN
                NDLUXL(JGL,K)=NSTA(JGL,K)+NONL(JGL,K)-1
              ELSE
                NDLUXL(JGL,K)=0
              ENDIF
            ENDIF
          ENDDO
        ENDDO

      ELSE
        NDGSAL = NDGSAG
        NDGENL = NDGENG
        DO JGL=NDGSAG,NDGENG
          NDLUNL(JGL,MYSETB)=NDLUNG
          NDLUXL(JGL,MYSETB)=NDLUXG
        ENDDO
      ENDIF

      NGPTOTA=0
      DO JGL=NDGUNL,NDGUXL
        NGPTOTA=NGPTOTA+NONL(NPTRFLOFF+JGL,MYSETB)
      ENDDO

      IF (NPROMA.GT.NGPTOTA.AND.LMESSP) THEN
        CALL ABOR1('NPROMA IS BIGGER THAN NGPTOTA : CHANGE IT')
      ENDIF

      DO JGL=NDGSAG,NDGLG
        RMU(JGL)=0.
      ENDDO

      IF (LOUTPUT.AND.LMPDIAG) THEN
        WRITE(UNIT=NULOUT,FMT='('' OUTPUT FROM ROUTINE SUEZONE '')')
        WRITE(UNIT=NULOUT,FMT='(" NGPTOTA = ",I5)')NGPTOTA
        WRITE(UNIT=NULOUT,FMT='('' '')')
        WRITE(UNIT=NULOUT,FMT='('' PARTITIONING INFORMATION '')')
        WRITE(UNIT=NULOUT,FMT='('' '')')
        IPROCB=MIN(32,NPRGPEW)
        WRITE(UNIT=NULOUT,FMT='(17X," SETB=",32(1X,I3))')
     &      (JB,JB=1,IPROCB)
        DO JA=1,NPRGPNS
          WRITE(UNIT=NULOUT,FMT='('' '')')
          IGLOFF=NPTRFRSTLAT(JA)
          IGL1=NFRSTLAT(JA)
          IGL2=NLSTLAT(JA)
          DO JGL=IGL1,IGL2
            IGL=IGLOFF+JGL-IGL1
            WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUNL=",
     &          32(1X,I3))') JA,JGL,(NDLUNL(IGL,JB),JB=1,IPROCB)
            WRITE(UNIT=NULOUT,FMT='(" SETA=",I3," LAT=",I3," NDLUXL=",
     &          32(1X,I3))') JA,JGL,(NDLUXL(IGL,JB),JB=1,IPROCB)
            WRITE(UNIT=NULOUT,FMT='('' '')')
          ENDDO
          WRITE(UNIT=NULOUT,FMT='('' '')')
        ENDDO
        WRITE(UNIT=NULOUT,FMT='('' '')')
        WRITE(UNIT=NULOUT,FMT='('' '')')
      ENDIF

      RETURN
      END SUBROUTINE SUEZONE
