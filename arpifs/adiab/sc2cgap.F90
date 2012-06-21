SUBROUTINE SC2CGAP(KVOR,KDIV,KU,KV,KUL,KVL,&
                   &KHV,KT,KQ,KO3,KW,KS,KPD,KVD,&
                   &KHVL,KTL,KQL,KO3L,KWL,KSL,KPDL,KVDL,&
                   &KHVM,KTM,KQM,KO3M,KWM,KSM,KPDM,KVDM,&
                   &KSV,KSVL,KSVM,KSP,KSPL,KSPM,KEVT,KCLD,&
                   &KOR,KORL,KORM,KFIELDS,KFIELDSFL,LDDERR,&
                   &LDOROG,LDEVT,KPSP,KFLEV,&
                   &KVDAUX,KVDAUXL,KVDAUXM,KFIELDAUX)

!**** *SC2CGAP* - Compute the pointers for the t0 gridpoint arrays

!     Purpose.  Compute the relative pointer adressess for the Fourier and
!     --------  gridpoint t and t-dt arrays (implicit equivalencing).

!**   Interface.
!     ----------
!        *CALL* *SC2CGAP(...)

!        Explicit arguments : 
!        --------------------  KVOR   -  pointer to vorticity   (output)
!                              KDIV   -  pointer to divergence  (output)
!                              KU     -  pointer to U           (output)
!                              KV     -  pointer to V           (output)
!                              KUL    -  pointer to dU/dl       (output)
!                              KVL    -  pointer to dV/dl       (output)
!                              KHV    -  pointer to thermodyn.  (output)
!                              KT     -  pointer to temperature (output)
!                              KQ     -  pointer to humidity    (output)
!                              KO3    -  pointer to ozone       (output)
!                              KW     -  pointer to water       (output)
!                              KS     -  pointer to snow        (output)
!                              KPD    -  pointer to pressure dep(output)
!                              KVD    -  pointer to vertical div(output)
!                              KHVL   -  pointer to thermodyn.  (output)
!                              KTL    -  pointer to temperature (output)
!                              KQL    -  pointer to humidity    (output)
!                              KO3L   -  pointer to ozone       (output)
!                              KWL    -  pointer to water       (output)
!                              KSL    -  pointer to snow        (output)
!                              KPDL   -  pointer to pressure dep(output)
!                              KVDL   -  pointer to vertical div(output)
!                              KHVM   -  pointer to thermodyn.  (output)
!                              KTM    -  pointer to temperature (output)
!                              KQM    -  pointer to humidity    (output)
!                              KO3M   -  pointer to ozone       (output)
!                              KWM    -  pointer to water       (output)
!                              KSM    -  pointer to snow        (output)
!                              KPDM   -  pointer to pressure dep(output)
!                              KVDM   -  pointer to vertical div(output)
!                              KSV    -  pointer to pass. scal. (output)
!                              KSVL   -  pointer to             (output)
!                              KSVM   -  pointer to             (output)
!                              KSP    -  pointer to surf.press. (output)
!                              KSPL   -  pointer to surf.press. (output)
!                              KSPM   -  pointer to surf.press. (output)
!                              KEVT   -  pointer to eta dot_top (output)
!                              KCLD   -  pointer to cloud frac. (output)
!                              KOR    -  pointer to orography.  (output)
!                              KORL   -  pointer to orography.  (output)
!                              KORM   -  pointer to orography.  (output)
!                              KFIELDS   - total number of Fourier fields (output)
!                              KFIELDSFL - Fourier fields except EW derivatives (output)
!                              LDDERR    - .TRUE. if der. req.  (input)
!                              LDOROG    - .TRUE. if orog. req. (input)
!                              KPSP      - 1 if PS is on this PE(input)
!                              KFLEV     - number of levels     (input)
!                              === pointers for auxiliary fields ===
!                              KVDAUX    - pointer to auxiliary vert.div(output)
!                              KVDAUXL   - pointer to auxiliary vert.div(output)
!                              KVDAUXM   - pointer to auxiliary vert.div(output)
!                              KFIELDAUX - total number of auxiliary Fourier fields (output)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-01
!        Modified 93-04-13 L. Labbe (Pointers for orography in GT0)
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 94-11-10 R. El Khatib (Pointers for NH variables)
!        Modified : 95-10-01 MPP Group *ECMWF* Adapted for distributed memory
!        Modified : 96-03 A. Untch (Pointer for grid-point prog. ozone)
!        Modified : 96-12-18 E. Holm (Changed call to include spectral ozone)
!        Modified : 02-09-30 P. Smolikova (auxiliary fields for d4 in NH)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,LVOR     ,LGRAQ    ,&
            &LADER    ,LUVDER   ,LGPUA    ,LGPQ     ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPO3    ,&
            &LSPL     ,LSPI     ,NUNDEFLD
USE YOMCT0   , ONLY : LNHDYN
USE YOMAUX   , ONLY : LVDAUX


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCLD
INTEGER_M :: KDIV
INTEGER_M :: KEVT
INTEGER_M :: KFIELDS
INTEGER_M :: KFIELDSFL
INTEGER_M :: KFIELDAUX
INTEGER_M :: KFLEV
INTEGER_M :: KHV
INTEGER_M :: KHVL
INTEGER_M :: KHVM
INTEGER_M :: KO3
INTEGER_M :: KO3L
INTEGER_M :: KO3M
INTEGER_M :: KOR
INTEGER_M :: KORL
INTEGER_M :: KORM
INTEGER_M :: KPD
INTEGER_M :: KPDL
INTEGER_M :: KPDM
INTEGER_M :: KPSP
INTEGER_M :: KQ
INTEGER_M :: KQL
INTEGER_M :: KQM
INTEGER_M :: KS
INTEGER_M :: KSL
INTEGER_M :: KSM
INTEGER_M :: KSP
INTEGER_M :: KSPL
INTEGER_M :: KSPM
INTEGER_M :: KSV
INTEGER_M :: KSVL
INTEGER_M :: KSVM
INTEGER_M :: KT
INTEGER_M :: KTL
INTEGER_M :: KTM
INTEGER_M :: KU
INTEGER_M :: KUL
INTEGER_M :: KV
INTEGER_M :: KVD
INTEGER_M :: KVDL
INTEGER_M :: KVDM
INTEGER_M :: KVL
INTEGER_M :: KVOR
INTEGER_M :: KW
INTEGER_M :: KWL
INTEGER_M :: KWM
INTEGER_M :: KVDAUX
INTEGER_M :: KVDAUXL
INTEGER_M :: KVDAUXM

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR
LOGICAL LDEVT
LOGICAL LDOROG



!     LOCAL INTEGER SCALARS
INTEGER_M :: IFTHER, IPTR, JV



!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------

KVOR=NUNDEFLD
KDIV=NUNDEFLD
KU  =NUNDEFLD
KV  =NUNDEFLD
KUL =NUNDEFLD
KVL =NUNDEFLD
KHV =NUNDEFLD
KT  =NUNDEFLD
KQ  =NUNDEFLD
KO3 =NUNDEFLD
KW  =NUNDEFLD
KS  =NUNDEFLD
KPD =NUNDEFLD
KVD =NUNDEFLD
KHVL=NUNDEFLD
KTL =NUNDEFLD
KQL =NUNDEFLD
KO3L=NUNDEFLD
KWL =NUNDEFLD
KSL =NUNDEFLD
KPDL=NUNDEFLD
KVDL=NUNDEFLD
KHVM=NUNDEFLD
KTM =NUNDEFLD
KQM =NUNDEFLD
KO3M=NUNDEFLD
KWM =NUNDEFLD
KSM =NUNDEFLD
KPDM=NUNDEFLD
KVDM=NUNDEFLD
KSV =NUNDEFLD
KSVL=NUNDEFLD
KSVM=NUNDEFLD
KSP =NUNDEFLD
KSPL=NUNDEFLD
KSPM=NUNDEFLD
KEVT=NUNDEFLD
KCLD=NUNDEFLD
KOR =NUNDEFLD
KORL=NUNDEFLD
KORM=NUNDEFLD
KVDAUX=NUNDEFLD
KVDAUXL=NUNDEFLD
KVDAUXM=NUNDEFLD

IPTR=1

!*       1.1      VORTICITY
IF(LVOR.AND.LADER.AND.LDDERR) THEN
  KVOR=IPTR
  IPTR=IPTR+KFLEV
ENDIF

!*       1.2      DIVERGENCE
IF(LADER.AND.LDDERR) THEN
  KDIV=IPTR
  IPTR=IPTR+KFLEV
ENDIF

!*       1.3      U
KU=IPTR
IPTR=IPTR+KFLEV

!*       1.4      V
KV=IPTR
IPTR=IPTR+KFLEV

!*       1.5      SURFACE PRESSURE
IF(KPSP == 1) THEN
  KSP=IPTR
  IPTR=IPTR+1
ENDIF

!*       1.6      PASSIVE SCALARS.
DO JV=1,NFPASS
  IF(JV == 1) THEN
    KSV=IPTR
  ENDIF
  IPTR=IPTR+KFLEV
ENDDO

!*       1.7      THERMODYNAMIC VARIABLES
IF(NFTHER > 0) THEN
  KHV=IPTR
  KT=IPTR
  IPTR=IPTR+KFLEV
  IF(LSPQ) THEN
    KQ    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF(LSPO3) THEN
    KO3   = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF(LSPL) THEN
    KW    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF(LSPI) THEN
    KS    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF(LNHDYN) THEN
    KPD   = IPTR
    IPTR  = IPTR + KFLEV
    KVD   = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
ENDIF


!*       1.8   OROGRAPHY

IF(LDOROG)THEN
  KOR =IPTR
  IPTR=IPTR+1
ENDIF

!     ------------------------------------------------------------------

!*       2.    NORTH-SOUTH DERIVATIVES.
!              ------------------------

IF(LADER.AND.LDDERR) THEN

!*       2.1      SURFACE PRESSURE
  IF(KPSP == 1) THEN
    KSPM=IPTR
    IPTR=IPTR+1
  ENDIF

!*       2.2      PASSIV SCALARS
  DO JV=1,NFPASS
    IF(JV == 1) THEN
      KSVM=IPTR
    ENDIF
    IPTR=IPTR+KFLEV
  ENDDO

!*       2.3      THERMODYNAMIC VARIABLES
  IF(LGRAQ) THEN
    IFTHER=NFTHER
  ELSE
    IFTHER=MIN(1,NFTHER)
  ENDIF
  IF(IFTHER > 0) THEN
    KHVM=IPTR
    KTM=IPTR
    IPTR=IPTR+KFLEV
    IF(LSPQ) THEN
      KQM   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPO3) THEN
      KO3M  = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPL) THEN
      KWM   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPI) THEN
      KSM   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LNHDYN) THEN
      KPDM  = IPTR
      IPTR  = IPTR + KFLEV
      KVDM  = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
  ENDIF

ENDIF

!*       2.4   OROGRAPHY

IF(LDOROG)THEN
  KORM=IPTR
  IPTR=IPTR+1
ENDIF

!*       2.5   ETA DOT_TOP

IF(LDEVT)THEN
  KEVT=IPTR
  IPTR=IPTR+1
ENDIF

KFIELDSFL=IPTR-1

!     ------------------------------------------------------------------

!*       3.    EAST-WEST DERIVATIVES.
!              ----------------------

IF(LUVDER.AND.LDDERR) THEN

!*       3.1      U
  KUL=IPTR
  IPTR=IPTR+KFLEV

!*       3.2      V
  KVL=IPTR
  IPTR=IPTR+KFLEV
ENDIF

IF(LADER.AND.LDDERR) THEN

!*       3.3      SURFACE PRESSURE
  IF(KPSP == 1) THEN
    KSPL=IPTR
    IPTR=IPTR+1
  ENDIF

!*       3.4      PASSIV SCALARS
  DO JV=1,NFPASS
    IF(JV == 1) THEN
      KSVL=IPTR
    ENDIF
    IPTR=IPTR+KFLEV
  ENDDO

!*       3.5      THERMODYNAMIC VARIABLES
  IF(LGRAQ) THEN
    IFTHER=NFTHER
  ELSE
    IFTHER=MIN(1,NFTHER)
  ENDIF
  IF(IFTHER > 0) THEN
    KHVL=IPTR
    KTL=IPTR
    IPTR=IPTR+KFLEV
    IF(LSPQ) THEN
      KQL   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPO3) THEN
      KO3L  = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPL) THEN
      KWL   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LSPI) THEN
      KSL   = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
    IF(LNHDYN) THEN
      KPDL  = IPTR
      IPTR  = IPTR + KFLEV
      KVDL  = IPTR
      IPTR  = IPTR + KFLEV
    ENDIF
  ENDIF

ENDIF

!*       3.6   OROGRAPHY

IF(LDOROG)THEN
  KORL=IPTR
  IPTR=IPTR+1
ENDIF

!     ------------------------------------------------------------------

!*       4.    TOTAL NUMBER OF FOURIER FIELDS.
!              --------------------------------

KFIELDS=IPTR-1

!     ------------------------------------------------------------------

!*       5.    UPPER AIR GRIDPOINT POINTERS (Must be kept as one block).
!              -----------------------------

IF (LGPUA) THEN
  IF (LGPQ) THEN
    KQ    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF (LGPO3) THEN
    KO3   = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF (LGPL) THEN
    KW    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF (LGPI) THEN
    KS    = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
  IF (LGPA) THEN
    KCLD  = IPTR
    IPTR  = IPTR + KFLEV
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       6.    AUXILIARY FIELDS IN NH
!              -----------------------

IPTR=1

IF (LVDAUX) THEN
  KVDAUX  = IPTR
  IPTR    = IPTR + KFLEV
  KVDAUXM = IPTR
  IPTR    = IPTR + KFLEV
  KVDAUXL = IPTR
  IPTR    = IPTR + KFLEV
ENDIF

KFIELDAUX = IPTR-1

RETURN
END SUBROUTINE SC2CGAP


