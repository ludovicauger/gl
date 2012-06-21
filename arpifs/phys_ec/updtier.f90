      SUBROUTINE UPDTIER(KSTEP,KRADFR,PTSTEP)

!**** *UPDTIER* - UPDATE TIME FOR ECMWF FULL RADIATION COMPUTATIONS

!     Purpose.
!     --------
!     UPDATE TIME OF THE MODEL + 1/2 TIME BETWEEN 2 FULL RADIATION STEPS

!**   Interface.
!     ----------
!        *CALL* *UPDTIER(KSTEP,KRADFR,PTSTEP)      from *ECRADFR*

!        Explicit arguments :
!        --------------------
!        KSTEP : TIME STEP INDEX
!        KRADFR: FREQUENCY OF FULL RADIATION COMPUTATIONS
!        PTSTEP: TIME STEP LENGTH

!        Implicit arguments :
!        --------------------
!        YOERIP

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
!        Jean-Jacques Morcrette             *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-02-22
!        Modified J-J Morcrette 95-06-29  2time-levels for radiation
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LTWOTL
      USE YOERIP   , ONLY : RIP0M    ,RCODECM  ,RSIDECM  ,RCOVSRM  ,
     &            RSIVSRM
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
      ZHGMT=REAL(MOD(NINT(ZSTATI)+NSSSSS,NINT(RDAY)))

      ZTETA=RTETA(ZTIMTR)
      ZDEASOM=RRS(ZTETA)
      ZDECLIM=RDS(ZTETA)
      ZEQTIMM=RET(ZTETA)
      ZSOVRM =ZEQTIMM+ZHGMT
      ZWSOVRM=ZSOVRM*2.*RPI/RDAY
      RIP0M=RI0*REA*REA/(ZDEASOM*ZDEASOM)


      RCODECM=COS(ZDECLIM)
      RSIDECM=SIN(ZDECLIM)

      RCOVSRM=COS(ZWSOVRM)
      RSIVSRM=SIN(ZWSOVRM)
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
      END SUBROUTINE UPDTIER
