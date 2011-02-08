SUBROUTINE CPUTQY ( KPROMA, KST, KPROF, KFLEV, PDT, KPGFL, &
 !  Pointeurs
 & KSLB1U9,KSLB1V9,KSLB1T9,KSLB1GFL9, &
 !  Variables 2D Input
 & PTENDH, PTENDT, PTENDU, PTENDV, PTENDGFL, &
 & PCP0, PDELP0, PTT0, PUT0, PVT0,&
 & PCP9, PDELP9, PTT9, PUT9, PVT9,&
 !  Variables 2D In/Out
 & PB1, PGMVT1, PGFLT1, &
 !  Variables 2D Out
 & PFDIS)

!     -----------------------------------------------------------------
!**** *CPUTQY*  EVOLUTION DE T, VENT , Q , QI , QL, QR, QS
!               ET  TKE.
!     -----------------------------------------------------------------

!     ARGUMENTS D'ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : DEBUT DE LA BOUCLE HORIZONTALE
!       KPROF : BORNE HORIZONTALE DES CALCULS
!       KFLEV : DIMENSION ET BORNE VERTICALE
!       PDT : PAS DE TEMPS EFFECTIF

!       PTENDH (KPROMA,KFLEV) : TENDANCE DE L'ENTHALPIE
!       PTENDQ ( IDEM ) : TENDANCE DE L'EAU VAPEUR
!       PTENDQI ( IDEM ) : TENDANCE DE L'EAU GLACE
!       PTENDQL ( IDEM ) : TENDANCE DE L'EAU LIQUIDE
!       PTENDQR ( IDEM ) : TENDANCE DE L'EAU PRECIPITANTE LIQUIDE
!       PTENDQS ( IDEM ) : TENDANCE DE L'EAU PRECIPITANTE SOLIDE
!       PTENDU, PTENDV (KPROMA,KFLEV) : TENDANCE DU VENT
!       PTENDTKE : TENDANCE DE L'ENERGIE KINETIQUE TURB.
!       PTENDT   : TENDANCE DE LA TEMPERATURE SI ON N'UTILISE PAS
!                  LES FLUXES, MAIS LES TENDANCES (HIRLAM OPTION)
!       PCP9 ( IDEM ) : CHALEUR SPECIFIQUE A T=9
!       PDELP9 ( IDEM ) : EPAISSEUR DE LA COUCHE A T=9
!       PTT9, PUT9, PVT9 (IDEM) : ETAT THERMODYNAMIQUE A T=9

!     ARGUMENTS IMPLICITES
!     --------------------
!       CONSTANTS UNIVERSELLES  = COMMON /YOMCST/:  RG,RCPD,RCPV,RCS,RCW

!     SORTIES
!     -------
!       PTT1, PQT1 (KPROMA,KFLEV): VARIABLES A FAIRE EVOLUER
!       PQIT1,PQLT1 (IDEM) : EAU SOL. ET LIQ. A FAIRE EVOLUER
!       PQST1,PQRT1 (IDEM) : EAU SOL. ET LIQ. PRECIPITANTE A FAIRE EVOLUER
!       PUT1, PVT1 (IDEM)    : VENT A FAIRE EVOLUER
!       PFDIS(KPROMA,0:KFLEV): FLUX ENTHALPIE DU A LA DISSIPATION EC
!       PTKET1               : ENERGIE KINETIQUE TURB. A FAIRE EVOLUER

!      02/01/92  Bonne Annee
!        Rediger par E.Bazile .
!      18/06/92 Modification par C.Dreveton (ajout PFDIS)
!      22/06/93 Modification par E.Bazile (ajout de l'eau liquide et solide )
!      07/03/95 Modification par E.Bazile (Optimisation des calculs)
!      07/10/04 Modification par F. Bouyssel (Lopez Ql/Qi/Qr prog. scheme)
!      25/01/06 Modification par F. Bouyssel (PTENDQS, PQST1)
!      01/06/06 Modification par B. Sass (PTENDTKE,PTKET1,PTENDT) 
!      30/10/06 Modification par F. Bouyssel (Bug correction found by M.Bellus)
!      02/10/06 Modification par M. Bellus (PTENDPTKE,LPTKE,L3MT,LSTRAPRO);
!               + corrected bug in ZTDCP comp. (missing snow, rain parts)
!      01/02/07 Modification par M.Janousek (ALARO pTKE is not *Dt, adding
!               pTKE tendency to T and enthalpy diss.flux)
!      26/04/10 Modification par Y.Bouteloup (Only one call to cputqy in mf_phys)
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMDIM   , ONLY : NFLSA
USE YOMCST   , ONLY : RG       ,RCPD     ,RCPV     ,RCW      ,RCS
USE YOMPHY   , ONLY : LCONDWT  ,LPROCLD, LECT      ,&
 & LPTKE     ,L3MT   ,LSTRAPRO
USE YHLOPTION, ONLY : LHL, LHLTEND
USE YOM_YGFL , ONLY : YGFL     , YGFLC, YQ      , YL      , YI      ,&
 & YS        ,YR      ,YTKE    
USE YOMSC2   , ONLY : NFLDSLB1
USE YOMGMV   , ONLY : YT1
 
!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPGFL(YGFL%NUMFLDS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1U9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1V9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1T9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1GFL9
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDU(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDT(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDGFL(KPROMA,KFLEV,YGFL%NUMFLDS)
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PCP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PDELP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PCP0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PDELP0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFDIS(KPROMA,0:KFLEV) 

REAL(KIND=JPRB)   ,TARGET, INTENT(INOUT) :: PB1(KPROMA,NFLDSLB1) 
REAL(KIND=JPRB)   ,TARGET, INTENT(INOUT) :: PGMVT1(KPROMA,KFLEV,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,KFLEV,YGFL%NDIM1)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, IPGFL, JGFL

!  Local pointers LSLAG choice
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZTT1
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZUT1
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZVT1
!  Local pointers LTWOTL choice
REAL(KIND=JPRB),DIMENSION(:,:),  POINTER :: ZCP
REAL(KIND=JPRB),DIMENSION(:,:),  POINTER :: ZDELP
REAL(KIND=JPRB),DIMENSION(:,:),  POINTER :: ZTT 
REAL(KIND=JPRB),DIMENSION(:,:),  POINTER :: ZUT 
REAL(KIND=JPRB),DIMENSION(:,:),  POINTER :: ZVT 

REAL(KIND=JPRB) :: ZCPF, ZFLAG, ZRDT, ZRRG, ZH
REAL(KIND=JPRB) :: ZDTT1(KPROMA,KFLEV),ZTDCP(KPROMA,KFLEV),ZDEC(KPROMA,KFLEV),ZRRGDELP(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL :: LLPREC, LLTKE

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPUTQY',0,ZHOOK_HANDLE)

!-----------------------------------------------------------------------

!  ------------------------------------------------------------
!   1. CALCUL DE L'EVOLUTION DU VENT , DE Q ET DE LA TEMPERATURE
!  ------------------------------------------------------------

LLPREC=LPROCLD.OR.L3MT.OR.LSTRAPRO
LLTKE=LECT.OR.LHL



IF (PDT <= 0.0_JPRB) THEN
  ZFLAG=0.0_JPRB
  ZRDT= 0.0_JPRB
ELSE
  ZFLAG=1.0_JPRB
  ZRDT= 1.0_JPRB/PDT
ENDIF
ZRRG   = 1.0_JPRB/RG
DO JROF=KST,KPROF
  PFDIS(JROF,0)=0.0_JPRB
ENDDO

! -------------------------------------------------------------------
! Define local pointers LSLAG choice
!  GMV variables
IF (LSLAG) THEN
  ZTT1 => PB1(:,KSLB1T9+1-NFLSA:)
  ZUT1 => PB1(:,KSLB1U9+1-NFLSA:)
  ZVT1 => PB1(:,KSLB1V9+1-NFLSA:)
ELSE
  ZTT1 => PGMVT1(:,:,YT1%MT)
  ZUT1 => PGMVT1(:,:,YT1%MU)
  ZVT1 => PGMVT1(:,:,YT1%MV)
ENDIF  

! -------------------------------------------------------------------
! Define local pointers LTWOTL choice
IF (LTWOTL) THEN
  ZCP    =>   PCP0(:,:) 
  ZDELP  =>   PDELP0(:,:)
  ZTT    =>   PTT0(:,:) 
  ZUT    =>   PUT0(:,:) 
  ZVT    =>   PVT0(:,:) 
ELSE
  ZCP    =>   PCP9(:,:) 
  ZDELP  =>   PDELP9(:,:)
  ZTT    =>   PTT9(:,:) 
  ZUT    =>   PUT9(:,:) 
  ZVT    =>   PVT9(:,:) 
ENDIF
! -------------------------------------------------------------------

!     Calculation of ZTDCP,ZDEC,ZRRGDELP,ZDTT1:
IF( LHL.AND.LHLTEND ) THEN
  ! ZDTT1 only:
!  DO JLEV=1,KFLEV
!    DO JROF=KST,KPROF
!      ZDTT1(JROF,JLEV)=PDT*PTENDT(JROF,JLEV)
!    ENDDO
!  ENDDO
ELSE
  ! ZTDCP:
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
       ZTDCP(JROF,JLEV)=(RCPV-RCPD)*PTENDGFL(JROF,JLEV,YQ%MP1)
    ENDDO   
    IF (LCONDWT) THEN
      DO JROF=KST,KPROF
        ZTDCP(JROF,JLEV) = ZTDCP(JROF,JLEV) &
         & + (RCW - RCPD)* PTENDGFL(JROF,JLEV,YL%MP1) &
         & + (RCS - RCPD)* PTENDGFL(JROF,JLEV,YI%MP1)
      ENDDO
    ENDIF
    IF (LLPREC) THEN
      DO JROF=KST,KPROF
        ZTDCP(JROF,JLEV) = ZTDCP(JROF,JLEV) &
         & + (RCW - RCPD)* PTENDGFL(JROF,JLEV,YR%MP1) &
         & + (RCS - RCPD)* PTENDGFL(JROF,JLEV,YS%MP1)
      ENDDO
    ENDIF
  ENDDO
  
! ZDEC,ZRRGDELP,ZDTT1:

  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZCPF = 1.0_JPRB / ( ZCP(JROF,JLEV) + PDT * ZTDCP(JROF,JLEV) )
      ZH = ZCP(JROF,JLEV) * ZTT(JROF,JLEV)
      ZDEC(JROF,JLEV) = ( ZUT(JROF,JLEV)*PTENDU(JROF,JLEV) &
       & + ZVT(JROF,JLEV)*PTENDV(JROF,JLEV) + 0.5_JPRB * PDT * &
       & ( (PTENDU(JROF,JLEV))**2 + (PTENDV(JROF,JLEV))**2 ) )
      ZRRGDELP(JROF,JLEV)=ZFLAG*ZRRG*ZDELP(JROF,JLEV)
      ZDTT1(JROF,JLEV) = ZFLAG * ( ZCPF * ( ZH - PDT*ZDEC(JROF,JLEV) &
       & + PDT * PTENDH(JROF,JLEV) ) - ZTT(JROF,JLEV) )
      IF (LPTKE) THEN
        ZDTT1(JROF,JLEV) = ZDTT1(JROF,JLEV) &
         & - ZFLAG*ZCPF*PDT*PTENDGFL(JROF,JLEV,YTKE%MP1)
      ENDIF
    ENDDO
  ENDDO

  
ENDIF

!      Calculation of PFDIS:
PFDIS(KST:KPROF,0)=0.0_JPRB
IF( .NOT.(LHL.AND.LHLTEND) ) THEN
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PFDIS(JROF,JLEV)= PFDIS(JROF,JLEV-1) &
       & + ZRRGDELP(JROF,JLEV)*ZDEC(JROF,JLEV)
    ENDDO
    IF (LPTKE) THEN
      DO JROF=KST,KPROF
        PFDIS(JROF,JLEV)= PFDIS(JROF,JLEV) &
         & + ZRRGDELP(JROF,JLEV)*PTENDGFL(JROF,JLEV,YTKE%MP1)
      ENDDO
    ENDIF
  ENDDO
ENDIF

!    Incrementation of PB1 (SL) or P[X]T1 (EUL) for GMV variables:
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    ZUT1(JROF,JLEV)=ZUT1(JROF,JLEV) + PDT*PTENDU(JROF,JLEV)
    ZVT1(JROF,JLEV)=ZVT1(JROF,JLEV) + PDT*PTENDV(JROF,JLEV)
    ZTT1(JROF,JLEV)=ZTT1(JROF,JLEV) + ZDTT1(JROF,JLEV)
  ENDDO
ENDDO

!    Incrementation of PB1 or PGFLT1 for GFL variables:
IF (LSLAG) THEN
       ! Increment PGFLT1 for non-advected GFL, PB1 for advected GFL.
  DO JGFL=1,YGFL%NUMFLDS
    IF (YGFLC(JGFL)%LT1) THEN
      IF (YGFLC(JGFL)%LADV) THEN
        IPGFL=KPGFL(YGFLC(JGFL)%MP1)
        DO JLEV=1,KFLEV
          DO JROF=KST,KPROF
            PB1(JROF,KSLB1GFL9+IPGFL+JLEV-NFLSA)= &
             & PB1(JROF,KSLB1GFL9+IPGFL+JLEV-NFLSA) &
             & + PDT*PTENDGFL(JROF,JLEV,YGFLC(JGFL)%MP1)
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          DO JROF=KST,KPROF
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)= &
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1) &
             & + PDT*PTENDGFL(JROF,JLEV,YGFLC(JGFL)%MP1)
          ENDDO
        ENDDO
      ENDIF
    ENDIF ! End of non-zero diabatic tendency for this GFL
  ENDDO
ELSE
  ! Increment PGFLT1.
  DO JGFL=1,YGFL%NUMFLDS
    IF (YGFLC(JGFL)%LT1) THEN
      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)= &
           & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1) &
           & + PDT*PTENDGFL(JROF,JLEV,YGFLC(JGFL)%MP1)
        ENDDO
      ENDDO
    ENDIF  ! End of non-zero diabatic tendency for this GFL
  ENDDO
ENDIF


!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPUTQY',1,ZHOOK_HANDLE)
END SUBROUTINE CPUTQY
