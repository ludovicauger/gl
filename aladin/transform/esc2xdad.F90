SUBROUTINE ESC2XDAD(KGL1,KGL2,LDDERR,PU,PV,PHV,PSV,PSP,&
                  &PUL,PVL,PHVL,PSVL,PSPL,KFFIELDS)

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
!                              KFFIELDS -  dimension for max number of fields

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
!        Modified : 99-11-09 P. Le Moigne reordering of arrays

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
INTEGER_M :: KFFIELDS

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR


REAL_B :: PU  (KFFIELDS,NPROMAG)
REAL_B :: PV  (KFFIELDS,NPROMAG)
REAL_B :: PSV (KFFIELDS,NPROMAG)
REAL_B :: PHV (KFFIELDS,NPROMAG)
REAL_B :: PSP (KFFIELDS,NPROMAG)
REAL_B :: PUL (KFFIELDS,NPROMAG)
REAL_B :: PVL (KFFIELDS,NPROMAG)
REAL_B :: PSVL(KFFIELDS,NPROMAG)
REAL_B :: PHVL(KFFIELDS,NPROMAG)
REAL_B :: PSPL(KFFIELDS,NPROMAG)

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


    DO JM=0,NMEN(JGL)
      IR  = NSTABUF(JGL)+2*JM+1
      II  = IR+1
      ZIM = REAL(JM,JPRB)*EXWN
      DO JLEV=1,NFLEVL*2
        PU(JLEV,II)=PU(JLEV,II)-ZIM*PUL(JLEV,IR)
        PU(JLEV,IR)=PU(JLEV,IR)+ZIM*PUL(JLEV,II)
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
      PSP(1,II)=PSP(1,II)-ZIM*PSPL(1,IR)
      PSP(1,IR)=PSP(1,IR)+ZIM*PSPL(1,II)
    ENDDO

!*       1.3   PASSIV SCALAR VARIABLES.
!        ------------------------------


    DO JM=0,NMEN(JGL)
      IR  = NSTABUF(JGL)+2*JM+1
      II  = IR+1
      ZIM = REAL(JM,JPRB)*EXWN
      DO JLEV=1,NFLEVL*NFPASS
        PSV(JLEV,II)=PSV(JLEV,II)-ZIM*PSVL(JLEV,IR)
        PSV(JLEV,IR)=PSV(JLEV,IR)+ZIM*PSVL(JLEV,II)
      ENDDO
    ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.
!        -------------------------------


    IF (LGRAQ) THEN
      IFTHER=NFTHER
    ELSE
      IFTHER=MIN(1,NFTHER)
    ENDIF

    DO JM=0,NMEN(JGL)
      IR  = NSTABUF(JGL)+2*JM+1
      II  = IR+1
      ZIM = REAL(JM,JPRB)*EXWN
      DO JLEV=1,NFLEVL*IFTHER
        PHV(JLEV,II)=PHV(JLEV,II)-ZIM*PHVL(JLEV,IR)
        PHV(JLEV,IR)=PHV(JLEV,IR)+ZIM*PHVL(JLEV,II)
      ENDDO
    ENDDO
  ENDIF

!*       1.5   END OF MAIN LOOP OVER LATITUDES
!        -------------------------------------
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESC2XDAD
