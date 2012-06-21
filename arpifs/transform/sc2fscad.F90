SUBROUTINE SC2FSCAD(KGL1,KGL2,LDDERR,PU,PV,PHV,&
                    &PSV,PSP,&
                    &PHVM,PSVM,PSPM,PUL,PVL,PHVL,PSVL,&
                    &PSPL,KFFIELDS)

!**** *SC2FSCAD* - Division by a*cos(theta), east-west derivatives

!     Purpose.
!     --------
!        In Fourier space divide u and v and all north-south
!        derivatives by a*cos(theta). Also compute east-west derivatives
!        of u,v,thermodynamic, passiv scalar variables and surface
!        pressure.

!**   Interface.
!     ----------
!        CALL SC2FSC(..)

!        Explicit arguments :  KGL1   - first latitude
!        --------------------  KGL2   - last latitude
!                              LDDERR - derivatives requested or not
!                              PU     - u-wind                  (input/output)
!                              PV     - v-wind                  (input/output)
!                              PHV    - thermodynamic variables  (input)
!                              PSV    - passive scalar variables (input)
!                              PSP    - surface pressure variable (input)
!                              KFFIELDS -  dimension for max number of fields 

!        Implicit arguments :  RACTHE (YOMLAP) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20 (From LTFOU1)
!        Modified : 93-04-15 L.Labbe (orography as control variable)
!        Modified : 96-02-20 L.Isaksen (Adapted for Message Passing)
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NPROMAG  ,&
            &LGRAQ    ,LADER    ,LUVDER
USE YOMLEG   , ONLY : RACTHE
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NMEN
USE YOMSC2   , ONLY : NSTABUF
USE YOMMP    , ONLY : MYSETW   ,NPTRLS   ,NPSP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KFFIELDS

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR


REAL_B ::  PU  (KFFIELDS,NPROMAG)
REAL_B ::  PV  (KFFIELDS,NPROMAG)
REAL_B ::  PSV (KFFIELDS,NPROMAG)
REAL_B ::  PHV (KFFIELDS,NPROMAG)
REAL_B ::  PSP (KFFIELDS,NPROMAG)
REAL_B ::  PUL (KFFIELDS,NPROMAG)
REAL_B ::  PVL (KFFIELDS,NPROMAG)
REAL_B ::  PSVL(KFFIELDS,NPROMAG)
REAL_B ::  PHVL(KFFIELDS,NPROMAG)
REAL_B ::  PSPL(KFFIELDS,NPROMAG)
REAL_B ::  PSVM(KFFIELDS,NPROMAG)
REAL_B ::  PHVM(KFFIELDS,NPROMAG)
REAL_B ::  PSPM(KFFIELDS,NPROMAG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFTHER, IGLOFF, II, IR, JGL, JLEV, JLON, JM, JV


!     ------------------------------------------------------------------

IF (LMESSP) THEN
  IGLOFF=NPTRLS(MYSETW)-KGL1
ELSE
  IGLOFF=0
ENDIF


!*       2.    EAST-WEST DERIVATIVES
!              ---------------------

DO JGL=KGL1,KGL2
  IF(LUVDER.AND.LDDERR)THEN

!*       2.1      U AND V.

    DO JM=0,NMEN(JGL)
      IR=NSTABUF(JGL)+2*JM+1
      II=IR+1
      DO JLEV=1,NFLEVL*2
        PU(JLEV,II)=PU(JLEV,II)-JM*RACTHE(JGL+IGLOFF)*PUL(JLEV,IR)
        PU(JLEV,IR)=PU(JLEV,IR)+JM*RACTHE(JGL+IGLOFF)*PUL(JLEV,II)
      ENDDO
    ENDDO
  ENDIF

!*       2.2   SURFACE PRESSURE.

  IF(LADER.AND.LDDERR)THEN

    IF (NPSP == 1) THEN
      DO JM=0,NMEN(JGL)
        IR=NSTABUF(JGL)+2*JM+1
        II=IR+1
        PSP(1,II)=PSP(1,II)-JM*RACTHE(JGL+IGLOFF)*PSPL(1,IR)
        PSP(1,IR)=PSP(1,IR)+JM*RACTHE(JGL+IGLOFF)*PSPL(1,II)
      ENDDO
    ENDIF

!*       2.3   PASSIV SCALAR VARIABLES.

    DO JM=0,NMEN(JGL)
      IR=NSTABUF(JGL)+2*JM+1
      II=IR+1
      DO JLEV=1,NFLEVL*NFPASS
        PSV(JLEV,II)=PSV(JLEV,II)&
         &-JM*RACTHE(JGL+IGLOFF)*PSVL(JLEV,IR)
        PSV(JLEV,IR)=PSV(JLEV,IR)&
         &+JM*RACTHE(JGL+IGLOFF)*PSVL(JLEV,II)
      ENDDO
    ENDDO

!*       2.4   THERMO-DYNAMIC VARIABLES.

    IF(LGRAQ) THEN
      IFTHER=NFTHER
    ELSE
      IFTHER=MIN(1,NFTHER)
    ENDIF
    DO JM=0,NMEN(JGL)
      IR=NSTABUF(JGL)+2*JM+1
      II=IR+1
      DO JLEV=1,NFLEVL*IFTHER
        PHV(JLEV,II)=PHV(JLEV,II)&
         &-JM*RACTHE(JGL+IGLOFF)*PHVL(JLEV,IR)
        PHV(JLEV,IR)=PHV(JLEV,IR)&
         &+JM*RACTHE(JGL+IGLOFF)*PHVL(JLEV,II)
      ENDDO
    ENDDO

  ENDIF

!     ------------------------------------------------------------------

!*       1.    DIVIDE U V AND N-S DERIVATIVES BY A*COS(THETA)
!              ----------------------------------------------


!*       1.1      U AND V.

  DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
    DO JLEV=1,NFLEVL*2
      PU(JLEV,JLON)=PU(JLEV,JLON)*RACTHE(JGL+IGLOFF)
    ENDDO
  ENDDO

!*       1.2   SURFACE PRESSURE.

  IF(LADER.AND.LDDERR)THEN

    IF (NPSP == 1) THEN
      DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
        PSPM(1,JLON)=PSPM(1,JLON)*RACTHE(JGL+IGLOFF)
      ENDDO
    ENDIF

!*       1.3   PASSIV SCALAR VARIABLES.

    DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
      DO JLEV=1,NFLEVL*NFPASS
        PSVM(JLEV,JLON)=PSVM(JLEV,JLON)*RACTHE(JGL+IGLOFF)
      ENDDO
    ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

    IF(LGRAQ) THEN
      IFTHER=NFTHER
    ELSE
      IFTHER=MIN(1,NFTHER)
    ENDIF
    DO JLEV=1,NFLEVL*IFTHER
      DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
        PHVM(JLEV,JLON)=PHVM(JLEV,JLON)*RACTHE(JGL+IGLOFF)
      ENDDO
    ENDDO
  ENDIF

!*       2.6   END OF MAIN LOOP OVER LATITUDES

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2FSCAD


