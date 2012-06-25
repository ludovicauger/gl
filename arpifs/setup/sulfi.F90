SUBROUTINE SULFI(KULOUT,KNMAX,KNCMAX,PSTRET,LDIMST,KNIMES,KFACTD)

!**** *SULFI* - Routine to initialize characteristics for LFI files
!               (designed for contraction/dilatation matrixes)

!     Purpose / But
!     -------------
!           Read namelist NAMLFI

!**   Interface
!     ---------
!        *CALL* *SULFI(...)*

!        Explicit arguments / Arguments explicites :
!        -------------------------------------------
! input / entree :
!              KULOUT   :  Logical unit for output
!              KNMAX    :  Lower truncation
!              KNCMAX   :  Upper truncation
!              PSTRET   :  Stretching coefficient
! output / sortie :
!              LDIMST   :  Option for printing statistics
!              KNIMES   :  Level for messages
!              KFACTD   :  Factor to enhance I/O on contr./dilat. matrixes

!        Implicit arguments / Arguments implicites :
!        -------------------------------------------
!              Namelist NAMLFI (INPUT)
!              Comdeck YOMLFI (OUTPUT) :

!     Reference
!     ---------
!        Note de travail ARPEGE n12 et additifs

!     Author / Auteur
!     ---------------
!        D. Giard  *METEO-FRANCE*

!     Modifications
!     -------------
!        Original    : 92-12-08
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard    : 94-07-26  separate factors for dilatation and rotation
!                                one or several OPEN/CLOSE of matrix files
!        K. YESSAD   : 99-04-13  adequate defaults for NFACTD and NFACTR
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLFI   , ONLY : NIMES    ,NFACTD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCMAX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRET 
LOGICAL           ,INTENT(OUT)   :: LDIMST 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNIMES 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KFACTD 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFACTD,ZFACTDREF,ZSIZE,ZSIZEREF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SULFI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! Some prints when opening or closing
! (0 : erreurs fatales/fatal errors  ; 2 : bavardages/chatch)

NIMES = 1

! * Granularity factor
IF (PSTRET > 1.0_JPRB) THEN
  ZSIZEREF=6232525._JPRB
  ZFACTDREF=10._JPRB
  ZSIZE=0.5_JPRB*REAL(KNMAX+1,JPRB)*REAL(KNMAX+2,JPRB)*REAL(KNCMAX+1,JPRB)&
   & -(1.0_JPRB/6._JPRB)*REAL(KNMAX,JPRB)*REAL(KNMAX+1,JPRB)*REAL(KNMAX+2,JPRB)
  ZFACTD=ZFACTDREF*ZSIZE/ZSIZEREF
  NFACTD=MAX(1,NINT(ZFACTD))
ELSE
  NFACTD=1
ENDIF

! * Upper bound to 120 to be consistent with the limits of the LFI software.
NFACTD=MIN(MAX(NFACTD,1),120)

! * Checkings.
WRITE(UNIT=KULOUT,FMT='(/,'' NAMELIST NAMLFI'')')
WRITE(UNIT=KULOUT,FMT=&
 & '(''   NFACTD ='',I3,''   NIMES ='',I3,/)') NFACTD,NIMES  

! * End.
LDIMST = .FALSE.
KNIMES = NIMES
KFACTD = NFACTD

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULFI',1,ZHOOK_HANDLE)
END SUBROUTINE SULFI
