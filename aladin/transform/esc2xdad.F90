SUBROUTINE ESC2XDAD(KGL1,KGL2,LDDERR,PU,PV,PHV,PSV,PSP,&
                  &PUL,PVL,PHVL,PSVL,PSPL)

!**** *ESC2XDAD* - East-west derivatives - adjoint

!     Purpose.
!     --------
!        In Fourier space,
!        compute east-west derivatives
!        of u,v,thermodynamic, passiv scalar variables and surface
!        pressure in the ALADIN case.

!**   Interface.
!     ----------
!        CALL ESC2XDAD(..)

!        Explicit arguments :  KGL1   - first latitude
!        --------------------  KGL2   - last latitude
!                              LDDERR - derivatives requested or not
!                              PU     - u-wind                  (input/output)
!                              PV     - v-wind                  (input/output)
!                              PHV    - thermodynamic variables  (input)
!                              PSV    - passive scalar variables (input)
!                              PSP    - surface pressure variable (input)
!                              ...L   - east/west deirivatives  (output)

!        Implicit arguments :  EXWN (YEMGEO) : (2*PI)/OLX
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!         ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NPROMAG  ,&
            &LGRAQ    ,LADER    ,LUVDER
USE YOMGEM   , ONLY : NMEN
USE YEMGEO   , ONLY : EXWN
USE YOMSC2   , ONLY : NSTABUF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR


REAL_B :: PU  (NPROMAG,NFLEVL)
REAL_B :: PV  (NPROMAG,NFLEVL)
REAL_B :: PSV (NPROMAG,NFLEVL,NFPASS)
REAL_B :: PHV (NPROMAG,NFLEVL,NFTHER)
REAL_B :: PSP (NPROMAG)
REAL_B :: PUL (NPROMAG,NFLEVL)
REAL_B :: PVL (NPROMAG,NFLEVL)
REAL_B :: PSVL(NPROMAG,NFLEVL,NFPASS)
REAL_B :: PHVL(NPROMAG,NFLEVL,NFTHER)
REAL_B :: PSPL(NPROMAG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFTHER, II, IR, JGL, JLEV, JM, JV

!     LOCAL REAL SCALARS
REAL_B :: ZIM


!-----------------------------------------------------------------------

!*       1.    EAST-WEST DERIVATIVES
!              ---------------------



DO JGL=KGL1,KGL2

  IF (LUVDER.AND.LDDERR) THEN

!*       1.1      U AND V.
!        -----------------


    DO JLEV=1,NFLEVL
      DO JM=0,NMEN(JGL)
        IR  = NSTABUF(JGL)+2*JM+1
        II  = IR+1
        ZIM = REAL(JM,JPRB)*EXWN
        PU(II,JLEV)=PU(II,JLEV)-ZIM*PUL(IR,JLEV)
        PU(IR,JLEV)=PU(IR,JLEV)+ZIM*PUL(II,JLEV)
        PV(II,JLEV)=PV(II,JLEV)-ZIM*PVL(IR,JLEV)
        PV(IR,JLEV)=PV(IR,JLEV)+ZIM*PVL(II,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF (LADER.AND.LDDERR) THEN

!*       1.2   SURFACE PRESSURE.
!        -----------------------


    DO JM=0,NMEN(JGL)
      IR  = NSTABUF(JGL)+2*JM+1
      II  = IR+1
      ZIM = REAL(JM,JPRB)*EXWN
      PSP(II)=PSP(II)-ZIM*PSPL(IR)
      PSP(IR)=PSP(IR)+ZIM*PSPL(II)
    ENDDO

!*       1.3   PASSIV SCALAR VARIABLES.
!        ------------------------------


    DO JV=1,NFPASS
      DO JLEV=1,NFLEVL
        DO JM=0,NMEN(JGL)
          IR  = NSTABUF(JGL)+2*JM+1
          II  = IR+1
          ZIM = REAL(JM,JPRB)*EXWN
          PSV(II,JLEV,JV)=PSV(II,JLEV,JV)-ZIM*PSVL(IR,JLEV,JV)
          PSV(IR,JLEV,JV)=PSV(IR,JLEV,JV)+ZIM*PSVL(II,JLEV,JV)
        ENDDO
      ENDDO
    ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.
!        -------------------------------


    IF (LGRAQ) THEN
      IFTHER=NFTHER
    ELSE
      IFTHER=MIN(1,NFTHER)
    ENDIF
    DO JV=1,IFTHER
      DO JLEV=1,NFLEVL
        DO JM=0,NMEN(JGL)
          IR  = NSTABUF(JGL)+2*JM+1
          II  = IR+1
          ZIM = REAL(JM,JPRB)*EXWN
          PHV(II,JLEV,JV)=PHV(II,JLEV,JV)-ZIM*PHVL(IR,JLEV,JV)
          PHV(IR,JLEV,JV)=PHV(IR,JLEV,JV)+ZIM*PHVL(II,JLEV,JV)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

!*       1.5   END OF MAIN LOOP OVER LATITUDES
!        -------------------------------------
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESC2XDAD
