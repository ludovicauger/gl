SUBROUTINE CPUTQY_AROME ( KPROMA, KSTART, KPROF, KFLEV, KDIM, PDT,&
 !  Variables 2D Input
 & PTENDT, PTENDR, PTENDU, PTENDV, PTENDD, PTENDTKE,PTENDEXT,&
 & PT,PQ,PC,PI,PR,PS,PG,PTKE,PU,PV,PW,&
 !  Variables 2D In/Out
 & PTT1, PQV1, PQC1, PQI1,PQR1,PQS1,PQG1,PTKE1,PEXT1,&
 & PUT1, PVT1, PVWVT1)  

!     --------------------------------------------
!**** *CPUTQY_AROME*  EVOLUTION DE T,  et des  QI et de la TKE
!     --------------------------------------------

!     ARGUMENTS D'ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : DEBUT DE LA BOUCLE HORIZONTALE
!       KPROF : BORNE HORIZONTALE DES CALCULS
!       KFLEV : DIMENSION ET BORNE VERTICALE
!       KDIM : SECONDE DIMENSION de PEXT1 (/= selon SL ou pas)
!       PDT : PAS DE TEMPS EFFECTIF

!       PTTS (KPROMA,KFLEV) : TENDANCE DE TEMPERATURE 
!       PRS ( KPROMA,KFLEV,NRR ) : TENDANCE DES Qi

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTS = COMMON /YOMARAR/: NRR

!     SORTIES
!     -------
!       PTT1(NPROMA,KFLEV): VARIABLES A FAIRE EVOLUER
!       PNEBH (NVCLIN_AROME): tableau contenant les Qi à faire évoluer
!       PQV1 : Qv au temps 1
!       PQL1 : Ql au temps 1
!       PQI1 : Qi au temps 1

!      03/03/03 Creation par Y. Seity et S. Malardel
!      04/07/27 Modif par G. Hello (to run Hydrostatic case)
!      05/09/28 Modif par Y. Seity (Add PTENDEXT)

! ----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMARAR   ,ONLY : NRR
USE YOMCT0   , ONLY : LNHDYN
USE YOM_YGFL , ONLY : NGFL_EXT
USE YOMDIM   , ONLY : NFLSUL

! ----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDR(KPROMA,KFLEV,NRR) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDU(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDTKE(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDEXT(KPROMA,KFLEV,NGFL_EXT) 
REAL(KIND=JPRB)                  :: PT(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQ(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PC(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PI(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PR(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PS(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PG(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTKE(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PU(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PV(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PW(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQV1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQC1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQI1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQR1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQS1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQG1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTKE1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEXT1(KPROMA,KDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVT1(KPROMA,KFLEV) 

! ----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, JEXT, IDIM0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPUTQY_AROME',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!  ------------------------------------------------------------
!   1. CALCUL DE L'EVOLUTION DE LA TEMPERATURE DU VENT ET TKE
!  ------------------------------------------------------------

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF

    PTT1(JROF,JLEV) = PTT1(JROF,JLEV)+PTENDT(JROF,JLEV)*PDT 
    PUT1(JROF,JLEV) = PUT1(JROF,JLEV)+PTENDU(JROF,JLEV)*PDT
    PVT1(JROF,JLEV) = PVT1(JROF,JLEV)+PTENDV(JROF,JLEV)*PDT
    PTKE1(JROF,JLEV) = PTKE1(JROF,JLEV)+PTENDTKE(JROF,JLEV)*PDT
  ENDDO
ENDDO

!  ------------------------------------------------------------
!   2. CALCUL DE L'EVOLUTION DES SCALAIRES PASSIFS
!  ------------------------------------------------------------
IDIM0=1
DO JEXT=1, NGFL_EXT
  IF (KDIM==(2+KFLEV)*NGFL_EXT) THEN
  ! cas ou advection SL, pour tenir compte des points de garde en bas
    IDIM0=IDIM0+NFLSUL
  ENDIF
  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
       PEXT1(JROF,IDIM0+JLEV-1) = PEXT1(JROF,IDIM0+JLEV-1)+&
                                &PTENDEXT(JROF,JLEV,JEXT)*PDT
    ENDDO
  ENDDO
  IDIM0=IDIM0+KFLEV
  IF (KDIM==(2+KFLEV)*NGFL_EXT) THEN
  ! cas ou advection SL, pour tenir compte des points de garde en haut
    IDIM0=IDIM0+NFLSUL
  ENDIF
ENDDO

!  ------------------------------------------------------------
!   3. CALCUL DE L'EVOLUTION DE w
!  ------------------------------------------------------------
IF(LNHDYN) THEN
  DO JLEV=1, KFLEV
    DO JROF=KSTART,KPROF
      PVWVT1(JROF,JLEV) = PVWVT1(JROF,JLEV)+PTENDD(JROF,JLEV)*PDT
    ENDDO
  ENDDO
ENDIF
     
!  ------------------------------------------------------------
!   4. CALCUL DE L'EVOLUTION DES HYDROMETEORES
!  ------------------------------------------------------------
DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF

    PQV1(JROF,JLEV)= PQV1(JROF,JLEV)+ PTENDR(JROF,JLEV,1)*PDT
    PQC1(JROF,JLEV)=PQC1(JROF,JLEV)+ PTENDR(JROF,JLEV,2)*PDT
    PQR1(JROF,JLEV)=PQR1(JROF,JLEV)+ PTENDR(JROF,JLEV,3)*PDT
    PQI1(JROF,JLEV)= PQI1(JROF,JLEV)+ PTENDR(JROF,JLEV,4)*PDT
    PQS1(JROF,JLEV)= PQS1(JROF,JLEV)+ PTENDR(JROF,JLEV,5)*PDT
    PQG1(JROF,JLEV)= PQG1(JROF,JLEV)+PTENDR(JROF,JLEV,6)*PDT

  ENDDO
ENDDO

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPUTQY_AROME',1,ZHOOK_HANDLE)
END SUBROUTINE CPUTQY_AROME
