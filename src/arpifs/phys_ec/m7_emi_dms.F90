SUBROUTINE M7_EMI_DMS   &
  &( KIDIA, KFDIA, KLON, &
  &  PCI  , PDMS , PLSM, PTS , PWIND, &
  &  PFLXM7 & 
  &)

!*** * M7_EMI_DMS* - SOURCE TERMS FOR DMS

!**   INTERFACE.
!     ----------
!          *M7_EMI_DMS* IS CALLED FROM *  *.

!     AUTHOR.
!     -------
!       S. Kloster , MPI 20020802
!       P. Stier   , MPI 20020601

!     MODIFICATIONS.
!     --------------
!       FROM original M7 *piston_velocity* and *dms_emissions* 
!       JJMorcrette 20100106 Adaptation to ECMWF IFS

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YO_AERO_M7  ,ONLY : NM7AER, NPIST
USE YO_AERO_TRAC,ONLY : IDT_DMS
USE YOMCST    ,ONLY : RTT

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON), PDMS(KLON), PLSM(KLON), PTS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWIND(KLON) 

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLXM7(KLON,NM7AER)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZVDMS(KLON), ZDMS_TER(KLON)
REAL(KIND=JPRB) :: ZCONS1, ZDMSCON, ZDMSEMISS &
  &             ,  ZKW   , ZSCHMIDT_DMS, ZSPEED, ZSST

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EMI_DMS',0,ZHOOK_HANDLE)

ZCONS1=32.064E-11_JPRB / 3600._JPRB

!----- for development and initial testing
  ZDMSCON=0._JPRB
  ZDMS_TER(:)=0._JPRB
!-----

DO JL=KIDIA,KFDIA
  ZVDMS(JL)= 0._JPRB

  IF (PLSM(JL) == 0._JPRB) THEN
!    zdmscon=PDMS(JL)   

!- 1. Schmidt number
    ZSST=PTS(JL)-RTT

!- 1.1  DMS Schmidt number after Andreae

!- limit SST to valid range as the polynomial gets negative for T > 35 C.
    ZSST=MIN(35._JPRB, ZSST)
  
    ZSCHMIDT_DMS=3652.047271_JPRB &
      &  +ZSST*(-246.99_JPRB + ZSST*(8.536397_JPRB -0.124397_JPRB*ZSST))
!
!- 2. piston velocity [cm/hr]
    ZSPEED=PWIND(JL)

    IF (NPIST == 1) THEN     ! Liss & Merlivat, 1986
      IF (ZSPEED > 3.6_JPRB .AND. ZSPEED <= 13._JPRB) THEN
        ZKW=2.85_JPRB*ZSPEED-9.65_JPRB
        ZVDMS(JL)=ZKW*(ZSCHMIDT_DMS/600._JPRB)**(-0.5_JPRB)
      ELSEIF (ZSPEED <= 3.6_JPRB) THEN
        ZKW=0.17_JPRB*ZSPEED
        ZVDMS(JL)=ZKW*(ZSCHMIDT_DMS/600._JPRB)**(-0.6667_JPRB)
      ELSE
        ZKW=5.9_JPRB*ZSPEED-49.3_JPRB
        ZVDMS(JL)=ZKW*(ZSCHMIDT_DMS/600._JPRB)**(-0.5_JPRB)
      ENDIF

    ELSEIF (NPIST == 2) THEN ! Wanninkhof, 1992
        ZKW=0.31_JPRB*ZSPEED*ZSPEED
        ZVDMS(JL)=ZKW*(ZSCHMIDT_DMS/660._JPRB)**(-0.5_JPRB)

    ELSEIF (NPIST == 3) THEN ! Nightingale, 2000
        ZKW=ZSPEED * (0.333_JPRB + ZSPEED*0.222_JPRB)
        ZVDMS(JL)=ZKW*(ZSCHMIDT_DMS/660._JPRB)**(-0.5_JPRB)

    ENDIF

    ZDMSEMISS=ZDMSCON*ZVDMS(JL)*ZCONS1
    PFLXM7(JL,IDT_DMS) = PFLXM7(JL,IDT_DMS) + ZDMSEMISS*(1._JPRB-PCI(JL))

  ENDIF

  PFLXM7(JL,IDT_DMS) = PFLXM7(JL,IDT_DMS) + ZDMS_TER(JL)

ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EMI_DMS',1,ZHOOK_HANDLE)
END SUBROUTINE M7_EMI_DMS
