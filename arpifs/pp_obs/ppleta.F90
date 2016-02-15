SUBROUTINE PPLETA(YDVAB,KPROMA,KST,KND,KLEV,KOPLEV,PXLEV,PS,PRESF,PRESHB,PRESHT,PVAH,PVBH)  

!**** *PPLETA*  - FULL-POS upper air pressure post-processing from eta system

!     PURPOSE.
!     --------
!        To compute upper air pressures from a given vertical hybrid system 
!         and the surface pressure.

!**   INTERFACE.
!     ----------
!       *CALL* *PPLETA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        * INPUT:
!        KPROMA  : horizontal dimension
!        KST     : start of work
!        KND     : depth of work
!        KLEV    : total number of levels in eta system     
!        KOPLEV  : numer of levels among all eta system
!        PXLEV   : indexes of output levels (as a real array)
!        PS      : output surface pressure
!        * OUTPUT:
!        PRESF   : full level pressures
!        PRESHB  : true half level pressures (on bottom full levels) 
!        PRESHT  : pseudo - half level pressures (on top full levels) 
!        * OPTIONAL INPUT:
!        PVAH    : function *A*                       
!        PVBH    : function *B*                       

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE YOMVERT  , ONLY : TVAB, VP00, TOPPRES
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVER  , ONLY : LVERTFE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVAB) , INTENT(INOUT) :: YDVAB
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOPLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXLEV(KOPLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESF(KPROMA,KOPLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESHB(KPROMA,KOPLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESHT(KPROMA,KOPLEV) 
!! the two following ones must be later replaced by:
!! TYPE(TVAB),OPTIONAL,INTENT(IN)      :: YDVAB
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PVAH(0:KLEV) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PVBH(0:KLEV) 

!     ------------------------------------------------------------------

TYPE(TVAB)      :: YLVAB
REAL(KIND=JPRB) :: ZPRESF(KPROMA,KLEV),ZPRESH(KPROMA,0:KLEV)

INTEGER(KIND=JPIM) :: JL
INTEGER(KIND=JPIM) :: IPTRLEV(KOPLEV) ! IPTRLEV : absolute indexes of levels
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gphpre.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPLETA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    COMPUTE OUTPUT PRESSURE LEVELS
!              ------------------------------

!        1.1   PRESSURES OF OUTPUT ETA SYSTEM

ZPRESH(KST:KND,KLEV)=PS(KST:KND)

IF (PRESENT(PVAH).AND.PRESENT(PVBH)) THEN
  ! allocation of YLVAB (cf. SUALLO code for YRVAB):
  ! future CALL ALLOCATE_TVAB(YLVAB) to be encapsulated in YOMGEM
  ALLOCATE(YLVAB%VAH(0:KLEV))
  ALLOCATE(YLVAB%VBH(0:KLEV))
  ALLOCATE(YLVAB%VALH(0:KLEV))
  ALLOCATE(YLVAB%VC(KLEV))
  ALLOCATE(YLVAB%VDELA(KLEV))
  ALLOCATE(YLVAB%VDELB(KLEV))
  IF (LVERTFE) ALLOCATE(YLVAB%VAF(0:KLEV))
  IF (LVERTFE) ALLOCATE(YLVAB%VBF(0:KLEV))

  ! fill YLVAB (cf. SUVERT code for YRVAB):
  !! VP00 and TOPPRES have been moved out of derived type; they should be general parameters
  !!YLVAB%VP00=VP00      
  !!YLVAB%TOPPRES=TOPPRES  
  DO JL=0,KLEV
    YLVAB%VAH(JL)=PVAH(JL)
    YLVAB%VBH(JL)=PVBH(JL)
    !!YLVAB%VALH(JL)=YLVAB%VAH(JL)/YLVAB%VP00
    YLVAB%VALH(JL)=YLVAB%VAH(JL)/VP00
  ENDDO
  DO JL=1,KLEV
    YLVAB%VC(JL)=YLVAB%VAH(JL)*YLVAB%VBH(JL-1)-YLVAB%VAH(JL-1)*YLVAB%VBH(JL)
    YLVAB%VDELA(JL)=YLVAB%VAH(JL)-YLVAB%VAH(JL-1)
    YLVAB%VDELB(JL)=YLVAB%VBH(JL)-YLVAB%VBH(JL-1)
  ENDDO
  IF (LVERTFE) THEN
    DO JL=1,KLEV
      YLVAB%VAF(JL)=0.5_JPRB*(YLVAB%VAH(JL)+YLVAB%VAH(JL-1))
      YLVAB%VBF(JL)=0.5_JPRB*(YLVAB%VBH(JL)+YLVAB%VBH(JL-1))
    ENDDO
  ENDIF
  CALL GPHPRE(KPROMA,KLEV,KST,KND,YLVAB,ZPRESH,PRESF=ZPRESF)
ELSE
  CALL GPHPRE(KPROMA,KLEV,KST,KND,YDVAB,ZPRESH,PRESF=ZPRESF)
ENDIF

!        1.2   SELECT EFFECTIVE OUTPUT UPPER AIR PRESSURES

DO JL=1,KOPLEV
  IPTRLEV(JL)=INT(PXLEV(JL),JPIM)
  PRESF (KST:KND,JL)=ZPRESF(KST:KND,IPTRLEV(JL))
  PRESHB(KST:KND,JL)=ZPRESH(KST:KND,IPTRLEV(JL))
  PRESHT(KST:KND,JL)=ZPRESH(KST:KND,IPTRLEV(JL)-1)
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPLETA',1,ZHOOK_HANDLE)
END SUBROUTINE PPLETA
