SUBROUTINE FPLAKE(KST,KEND,KFPROMA,KICLAC,PIVG,PCLI,PROW)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCLI   , ONLY : NTPLAC   ,NTPMER

#ifdef DOC

!**** *FPLAKE*  - FULL-POS corrector for lakes & islands : overwrite with
!                 climatology data

!     PURPOSE.
!     --------
!        To correct physical fields after the horizontal interpolations or
!        biperiodicisations so that lakes & islands points are overwritten
!        with climatology data

!**   INTERFACE.
!     ----------
!       *CALL* *FPLAKE*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KST    : first output point in row
!         KEND   : last output point in row
!         KFPROMA: length of the output row
!         KICLAC : Lake/Island indicator
!                  =1 : lake created
!                  =2 : island created
!         PIVG   : Index of vegetation
!         PCLI   : climatology field to use

!        OUTPUT:
!         PROW  : output row for physics

!        IMPLICIT ARGUMENTS
!        ------------------
!          see modules.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       none.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        JAOUAD BOUTAHAR *MAROC-METEO* & RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-03-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KICLAC(KFPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIVG(KFPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLI(KFPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROW(KFPROMA) 
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1. CORRECTION FOR LAKE & ISLANDS
!           -----------------------------

IF (LHOOK) CALL DR_HOOK('FPLAKE',0,ZHOOK_HANDLE)
DO JI=KST,KEND
! lakes created and identified in climatology :
  IF ( KICLAC(JI) == 1 .AND. NINT(PIVG(JI)) == NTPLAC ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! lakes created but not identified in climatology :
  IF ( KICLAC(JI) == 1 .AND. NINT(PIVG(JI)) == NTPMER ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! lakes identified in climatology but not created : 
  IF ( KICLAC(JI) /= 1 .AND. NINT(PIVG(JI)) == NTPLAC ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
! Island created :
  IF ( KICLAC(JI) == 2 ) THEN
    PROW(JI)=PCLI(JI)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('FPLAKE',1,ZHOOK_HANDLE)
END SUBROUTINE FPLAKE
