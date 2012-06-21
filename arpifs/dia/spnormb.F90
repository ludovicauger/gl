SUBROUTINE SPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : NASM0    ,NASRN    ,MYMS

#ifdef DOC

!**** *SPNORMB* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *SPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)

!        Explicit arguments :
!        --------------------
!        PX      : Input array
!        PSN     : spectrum at constant n
!        PSM     : spectrum at constant m
!        KLEV    : level of computation
!        PMET    : Metric
!        KFLEV   : first dimensioning of output arrays.
!        KFLSUR  : first dimensioning of input array.
!        LDNWAVE : .TRUE. to compute spectrum at constant n
!        KNML    : local wavenumber m

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORMBM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 97-02-02 L.Isaksen   Merged with MP version
!      R. El Khatib 99-02-09 LDNWAVE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KFLSUR,NSPEC2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNML 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN(KFLEV,NUMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSM(KFLEV,NUMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMET(0:NSMAX) 
LOGICAL           ,INTENT(IN)    :: LDNWAVE 
INTEGER(KIND=JPIM) :: INM, ISP, ISP0, JM, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    COMPUTE for a given n (=KNM).
!              -----------------------------

IF (LHOOK) CALL DR_HOOK('SPNORMB',0,ZHOOK_HANDLE)
INM=MYMS(KNML)
IF (LDNWAVE) THEN
  PSN(KLEV,KNML)=0.0_JPRB
  DO JM=NASRN(INM),1,-1
    ISP=NASM0(JM)+(INM-JM)*2
    PSN(KLEV,KNML)=PSN(KLEV,KNML)+2.0_JPRB*(PX(KLEV,ISP  )**2+PX(KLEV,ISP+1)**2)
  ENDDO
  ISP0=NASM0(0)+INM*2
  PSN(KLEV,KNML)=(PSN(KLEV,KNML)+PX(KLEV,ISP0)**2)*PMET(INM)
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTE for a given m (=KNM).
!              -----------------------------

PSM(KLEV,KNML)=0.0_JPRB
IF(INM == 0)THEN
  DO JN=0,NSMAX
    ISP=NASM0(0)+JN*2
    PSM(KLEV,KNML)=PSM(KLEV,KNML)+PMET(JN)*PX(KLEV,ISP)**2
  ENDDO
ELSE
  DO JN=INM,NSMAX
    ISP=NASM0(INM)+(JN-INM)*2
    PSM(KLEV,KNML)=PSM(KLEV,KNML)+2.0_JPRB*PMET(JN)*&
     & (PX(KLEV,ISP)**2+PX(KLEV,ISP+1)**2)  
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNORMB',1,ZHOOK_HANDLE)
END SUBROUTINE SPNORMB
