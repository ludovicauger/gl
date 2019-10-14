SUBROUTINE M7_EMI_CAR &
  &( YDCOMPO,YDRIP,KIDIA, KFDIA, KLON , &
  &  PCI  , PGELAM,PGEMU, PLSM , PWIND, &
  &  PBCBF, PBCFF, PBCGF, POMBF, POMFF, POMGF, & 
  &  PFLXM7 & 
  &)

!*** * M7_EMI_CAR* - SOURCE TERMS FOR ORGANIC AND BLACK CARBON AEROSOLS

!**   INTERFACE.
!     ----------
!          *M7_EMI_CAR* IS CALLED FROM *  *.

!     AUTHOR.
!     -------
!       H. Feichter, MPI 20020802
!       P. Stier   , MPI 20020601

!     MODIFICATIONS.
!     --------------
!        FROM original M7 *carbon_emissions*
!        JJMorcrette 20100106 Rewritten for ECMWF IFS

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YO_AERO_M7,ONLY : NM7AER, RCARBON_NH, RCARBON_SH, ROM2OC &
  &                   , RM2N_BCKI_FF, RM2N_BCKI_BB, RM2N_OCKI_FF, RM2N_OCKI_BB &
  &                   , RM2N_OCKS_BB, RM2N_OCKI_BG, RM2N_OCKS_BG               & 
  &                   , RBB_WSOC_PERC, RBGE_WSOC_PERC 
USE YO_AERO_TRAC,ONLY: IDT_MBCKI, IDT_MOCKI, IDT_MOCKS, IDT_NKI, IDT_NKS
USE YOMCST   , ONLY : RPI, RDAY
USE YOMRIP   , ONLY : TRIP
USE YOMCOMPO , ONLY : TCOMPO

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

TYPE(TCOMPO)      ,INTENT(INOUT) :: YDCOMPO
TYPE(TRIP)        ,INTENT(INOUT) :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON), PGELAM(KLON), PGEMU(KLON), PLSM(KLON), PWIND(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBCBF(KLON), PBCFF(KLON), PBCGF(KLON), POMBF(KLON), POMFF(KLON), POMGF(KLON)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLXM7(KLON,NM7AER)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: IMON
INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZDIURN(KLON), ZBCGF(KLON), ZOMGF(KLON)
REAL(KIND=JPRB) :: ZGLAT(KLON) , ZGLON(KLON)
REAL(KIND=JPRB) :: ZCARBSEAS   , ZDEGRAD    , ZLOCALTIM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EMI_CAR',0,ZHOOK_HANDLE)
ASSOCIATE(LCOMPO_DCBB=>YDCOMPO%LCOMPO_DCBB, &
 & RHGMT=>YDRIP%RHGMT)
!-----------------------------------------------------------------------

ZDEGRAD=180._JPRB/RPI

!-- for development
  IMON=4
!------------------

DO JL=KIDIA,KFDIA
  ZGLON(JL)=PGELAM(JL)*ZDEGRAD
  ZGLAT(JL)=ASIN(PGEMU(JL))*ZDEGRAD
  ZLOCALTIM =RHGMT + ZGLON(JL)/360._JPRB*RDAY
  ZDIURN(JL)=COS( ((ZLOCALTIM-54000._JPRB)/RDAY) * 2._JPRB*RPI)+1._JPRB
  IF (ZGLAT(JL) > 0._JPRB) THEN
    ZCARBSEAS=RCARBON_NH(IMON)
  ELSE
    ZCARBSEAS=RCARBON_SH
  ENDIF
ENDDO
IF (.NOT.LCOMPO_DCBB) THEN
  ZDIURN(KIDIA:KFDIA)=1.0_JPRB
ENDIF

!*     1.    Apply the emissions
!            -------------------

DO JL=KIDIA,KFDIA
  IF (PBCGF(JL) < 0._JPRB) THEN
    ZBCGF(JL) = -PBCGF(JL)
  ELSE
    ZBCGF(JL) = PBCGF(JL)
  ENDIF 
  IF (POMGF(JL) < 0._JPRB) THEN
    ZOMGF(JL) = -POMGF(JL)
  ELSE
    ZOMGF(JL) = POMGF(JL)
  ENDIF

!*      1.1   BLACK CARBON
!             ------------

!-- Black carbon: Anthropogenic: fossil fuel

  PFLXM7(JL,IDT_MBCKI) = PBCFF(JL) * ZCARBSEAS
  PFLXM7(JL,IDT_NKI)   = PFLXM7(JL,IDT_NKI)   + PBCFF(JL) * ZCARBSEAS * RM2N_BCKI_FF

!-- Black carbon: Add biomass burning and GFED contribution

  PFLXM7(JL,IDT_MBCKI) = PFLXM7(JL,IDT_MBCKI) + PBCBF(JL)*ZDIURN(JL) + ZBCGF(JL)
  PFLXM7(JL,IDT_NKI)   = PFLXM7(JL,IDT_NKI)   +(PBCBF(JL)*ZDIURN(JL) + ZBCGF(JL)) * RM2N_BCKI_BB


!*      1.2   ORGANIC CARBON
!             --------------
 
!-- Organic carbon: Anthropogenic: fossil fuel

  PFLXM7(JL,IDT_MOCKI) = POMFF(JL) * ZCARBSEAS * ROM2OC
  PFLXM7(JL,IDT_NKI)   = PFLXM7(JL,IDT_NKI)   + POMFF(JL) * ZCARBSEAS * ROM2OC * RM2N_OCKI_FF


!-- Organic carbon: Add biomass burning and GFED contribution: Insoluble contribution

  PFLXM7(JL,IDT_MOCKI) = PFLXM7(JL,IDT_MOCKI) +(POMBF(JL)*ZDIURN(JL) + ZOMGF(JL)) * ROM2OC * (1._JPRB-RBB_WSOC_PERC)
  PFLXM7(JL,IDT_NKI)   = PFLXM7(JL,IDT_NKI)   +(POMBF(JL)*ZDIURN(JL) + ZOMGF(JL)) * ROM2OC * (1._JPRB-RBB_WSOC_PERC) * RM2N_OCKI_BB

!-- Organic carbon: Add biomass burning and GFED contribution: Soluble contribution

  PFLXM7(JL,IDT_MOCKS) = PFLXM7(JL,IDT_MOCKS) + ZOMGF(JL) * ROM2OC * RBB_WSOC_PERC
  PFLXM7(JL,IDT_NKS)   = PFLXM7(JL,IDT_NKS)   + ZOMGF(JL) * ROM2OC * RBB_WSOC_PERC * RM2N_OCKS_BB


!-- Organic carbon: Add biogenic contribution: Insoluble contribution

  PFLXM7(JL,IDT_MOCKI) = PFLXM7(JL,IDT_MOCKI) + POMBF(JL)*ZDIURN(JL) * ROM2OC * (1._JPRB-RBGE_WSOC_PERC)
  PFLXM7(JL,IDT_NKI)   = PFLXM7(JL,IDT_NKI)   + POMBF(JL)*ZDIURN(JL) * ROM2OC * (1._JPRB-RBGE_WSOC_PERC) * RM2N_OCKI_BG

!-- Organic carbon: Add biogenic contribution: Soluble contribution

  PFLXM7(JL,IDT_MOCKS) = PFLXM7(JL,IDT_MOCKS) + POMBF(JL)*ZDIURN(JL) * ROM2OC * RBGE_WSOC_PERC
  PFLXM7(JL,IDT_NKS)   = PFLXM7(JL,IDT_NKS)   + POMBF(JL)*ZDIURN(JL) * ROM2OC * RBGE_WSOC_PERC * RM2N_OCKS_BG

!- 
ENDDO

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_EMI_CAR',1,ZHOOK_HANDLE)
END SUBROUTINE M7_EMI_CAR
