      SUBROUTINE UPDTIER15(KSTEP,KRADFR,PTSTEP)

!**** *UPDTIER15* - UPDATE TIME FOR ECMWF FULL RADIATION COMPUTATIONS
!****               FROZEN VERSION (CYCLE 15) OF UPDTIER

!     Purpose.
!     --------
!     UPDATE TIME OF THE MODEL + 1/2 TIME BETWEEN 2 FULL RADIATION STEPS

!**   Interface.
!     ----------
!        *CALL* *UPDTIER15(KSTEP,KRADFR,PTSTEP)      from *ECRADFR15*

!        Explicit arguments :
!        --------------------
!        KSTEP : TIME STEP INDEX
!        KRADFR: FREQUENCY OF FULL RADIATION COMPUTATIONS
!        PTSTEP: TIME STEP LENGTH

!        Implicit arguments :
!        --------------------
!        YOMRIP15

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
!        96-11: Ph. Dandin. Meteo-France
!        Original : 93-02-22 by Jean-Jacques Morcrette *ECMWF*

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LTWOTL
      USE YOMRIP15 , ONLY : RIP0M15  ,RCODECM15,RSIDECM15,RCOVSRM15,
     &            RSIVSRM15
      USE YOMRIP   , ONLY : NSSSSS   ,RTIMST   ,RTIMTR
      USE YOMCST   , ONLY : RPI      ,RDAY     ,REA      ,REPSM    ,
     &            RI0      ,RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD

      IMPLICIT LOGICAL(L)
#include "fctast.h"
#include "fcttim.h"
#include "fcttrm.h"
!     ------------------------------------------------------------------

!          1.  TIME EQUATION
!              -------------



      ITIME=NINT(PTSTEP)
      IF (LTWOTL) THEN
        IZT=NINT(PTSTEP*(REAL(KSTEP)+0.5))
      ELSE
        IZT=ITIME*KSTEP
      ENDIF
      IZT=ITIME*KSTEP

      ZSTATI=REAL(IZT)+0.5*KRADFR*ITIME
      ISTADD=IZT/NINT(RDAY)
      ISTASS=MOD(IZT,NINT(RDAY))
      ZTIMTR=RTIMST+ZSTATI
      IHGMT=MOD(NINT(ZSTATI)+NSSSSS,NINT(RDAY))
      ZHGMT=REAL(IHGMT)

      ZTETA=RTETA(ZTIMTR)
      ZDEASOM=RRS(ZTETA)
      ZDECLIM=RDS(ZTETA)
      ZEQTIMM=RET(ZTETA)
      ZSOVRM =ZEQTIMM+ZHGMT
      ZWSOVRM=ZSOVRM*2.*RPI/RDAY
      RIP0M15=RI0*REA*REA/(ZDEASOM*ZDEASOM)


      RCODECM15=COS(ZDECLIM)
      RSIDECM15=SIN(ZDECLIM)

      RCOVSRM15=COS(ZWSOVRM)
      RSIVSRM15=SIN(ZWSOVRM)
      ZTHETOZ=RTETA(RTIMTR)
      ZANGOZC=REL(ZTHETOZ)-1.7535
      ZCOTHOZ=COS(ZANGOZC)
      ZSITHOZ=SIN(ZANGOZC)

!     ------------------------------------------------------------------

!          2.  COMPUTES TIME-DEPENDENT PARAMETERS FOR OZONE CLIMATOLOGY
!              --------------------------------------------------------


      CALL SUECOZO (ZANGOZC)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE UPDTIER15
