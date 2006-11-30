SUBROUTINE EBALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,KMSMAX,KESM0,KSPEC2,PVOR,PZ)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : ROMEGA
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M  ,NPME   ,RLEPINM
USE YEMGEO   , ONLY : ERPK

!**** *BALADS*  - Selfadjoint linear balance equation (constant f)
!                              for ALADIN

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height conversion

!**   Interface.
!     ----------
!        *CALL* *EBALADS(LDADD,PNOR,KFIELD,KFLSUR,KUMP,KSMAX,KASM0,
!                           KSPEC2,PVOR:input,PZ:output)

!     Explicit arguments :
!     --------------------
!      Input:
!        LDADD switch : true if operator is additive,
!                       false if PZ is overwritten
!        PNOR normalization factor of PZ (1 for Phi, 1/RG for height)
!        KFIELD number of fields to process
!        KFLSUR array dimension
!        KUMP number of spectral zonal waves handled by this PE
!        KSMAX truncation n of spectral arrays
!        KASM0(0:KSMAX) index of spectral array coeff (n,m) for each m
!        KSPEC2 dimension of spectral arrays=(ksmax+1)*(ksmax+2)
!        PVOR(KFLSUR,KSPEC2) input vorticity fields
!        PZ(KFLSUR,KSPEC2) equivalent height perturbations in geostrophic
!                      framework including beta effect

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Solve linear balance equation in spectral space
!       to convert vorticity into geopotential.
!       WARNING: the mean height PZ(KESM0(0)) is set to zero regardless
!          of LDADD. One should set it to 5560m for z500 field.
!          (In the adjoint, the mean vorticity gradient is always zero.)
!       Method.
!       solve phi=f*lepin.vor

!    Remark:   Is it OK in ALADIN to overwrite mean wind??????
!    -------

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Rochas,la Meteorologie, V-17-1971,p.32 (in French).
!          (spherical geometry)
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Grgeor Gregoric *CNRM/GMAP/EXT*    (based on BALADS)

!     Modifications.
!     --------------
!        Original : 97-06-27
!        Modified : 97-11-13 A. Horanyi  phasing with ARPEGE
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
LOGICAL           ,INTENT(IN)    :: LDADD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KESM0(0:KMSMAX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(KFLSUR,KSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZ(KFLSUR,KSPEC2) 
INTEGER(KIND=JPIM) :: IM, INM, JF, JMLOC, JN, JNM

REAL(KIND=JPRB) :: Z_RCCOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

!*    1. SOLVE LINEAR BALANCE EQUATION.
!        ------------------------------

IF (LHOOK) CALL DR_HOOK('EBALADS',0,ZHOOK_HANDLE)
DO JF=1,KFIELD
  IF (.NOT.LDADD) THEN
    DO JNM=1,KSPEC2
      PZ(JF,JNM)=0.0_JPRB
    ENDDO
  ENDIF

!      The mean is always zero

  PZ(JF,KESM0(0))=0.0_JPRB

!      Balance vorticity (s-1) ---> geopotential height (m)

  Z_RCCOR=2.0_JPRB*ROMEGA*ERPK

  DO JMLOC=1,KUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=KESM0(IM)+JN
      PZ(JF,INM)=PZ(JF,INM)+Z_RCCOR*RLEPINM(NPME(IM)+JN/4)*PVOR(JF,INM)*PNOR
    ENDDO
  ENDDO

ENDDO
IF (LHOOK) CALL DR_HOOK('EBALADS',1,ZHOOK_HANDLE)
END SUBROUTINE EBALADS
