SUBROUTINE CPUTQY_AROME(YDDIMV,YDGMV, KPROMA, KSTART, KPROF, KFLEV, PDT, KPGFL, &
 !  Pointeurs
 & KSLB1U9,KSLB1V9,KSLB1T9,KSLB1GFL9,KSLB1VD9,&
 !  Variables 2D Input
 & PTENDT, PTENDGFL, PTENDU, PTENDV, PTENDD,&
 !  Variables 2D In/Out
 & PB1, PGMVT1, PGFLT1)

!     --------------------------------------------
!**** *CPUTQY_AROME*  EVOLUTION DE T,  et des  QI et de la TKE
!     --------------------------------------------

!     ARGUMENTS D'ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : DEBUT DE LA BOUCLE HORIZONTALE
!       KPROF : BORNE HORIZONTALE DES CALCULS
!       KFLEV : DIMENSION ET BORNE VERTICALE
!       KFLDN, KFLDX : SECONDE DIMENSION de PEXT1 (/= selon SL ou pas)
!       PDT : PAS DE TEMPS EFFECTIF

!       PTTS (KPROMA,KFLEV) : TENDANCE DE TEMPERATURE 
!       PRS ( KPROMA,KFLEV,NRR ) : TENDANCE DES Qi

!     ARGUMENTS IMPLICITES
!     --------------------

!     SORTIES
!     -------
!       PTT1(NPROMA,KFLEV): VARIABLES A FAIRE EVOLUER
!       PNEBH (NVCLIN_AROME): tableau contenant les Qi à faire évoluer
!       PQV1 : Qv au temps 1
!       PQL1 : Ql au temps 1
!       PQI1 : Qi au temps 1

!     Modifications
!     -------------
!   03/03/03 Creation par Y. Seity et S. Malardel
!   04/07/27 Modif par G. Hello (to run Hydrostatic case)
!   05/09/28 Modif par Y. Seity (Add PTENDEXT)
!   25-Jan-08 K. Yessad: bug correction for EXT.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      07/12/18 Modif par Y. Seity (Add Hail PQH1)
!   26-Apr-2010 Modif par Y.Bouteloup (Only one call to cputqy_arome in mf_phys)
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ----------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN, LSLAG
USE YOM_YGFL , ONLY : YGFL
USE PTRSLB1  , ONLY : YRPTRSLB1

! ----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPGFL(YGFL%NUMFLDS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1U9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1V9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1T9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1GFL9
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1VD9
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDGFL(KPROMA,KFLEV,YGFL%NUMFLDS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDU(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTENDD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,TARGET, INTENT(INOUT) :: PB1(KPROMA,YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,TARGET, INTENT(INOUT) :: PGMVT1(KPROMA,KFLEV,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,KFLEV,YGFL%NDIM1)
! ----------------------------------------------------------------------------
!  Local pointers LSLAG choice
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZTT1
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZUT1
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZVT1
REAL(KIND=JPRB),DIMENSION(:,:),    POINTER :: ZDT1

INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL, IPGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPUTQY_AROME',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NFLSA=>YDDIMV%NFLSA, &
 & YT1=>YDGMV%YT1, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1)

! ----------------------------------------------------------------------------

!  ------------------------------------------------------------
!   1. CALCUL DE L'EVOLUTION DES GMV (TEMPERATURE,VENT, et w)
!  ------------------------------------------------------------

! -------------------------------------------------------------------
! Define local pointers LSLAG choice
!  GMV variables
IF (LSLAG) THEN
  ZTT1 => PB1(:,KSLB1T9+1-NFLSA:)
  ZUT1 => PB1(:,KSLB1U9+1-NFLSA:)
  ZVT1 => PB1(:,KSLB1V9+1-NFLSA:)
  ZDT1 => PB1(:,KSLB1VD9+1-NFLSA:)
ELSE
  ZTT1 => PGMVT1(:,:,YT1%MT)
  ZUT1 => PGMVT1(:,:,YT1%MU)
  ZVT1 => PGMVT1(:,:,YT1%MV)
  ZDT1 => PGMVT1(:,:,YT1%MSVD)
ENDIF  

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZTT1(JROF,JLEV)=ZTT1(JROF,JLEV) + PDT*PTENDT(JROF,JLEV)
    ZUT1(JROF,JLEV)=ZUT1(JROF,JLEV) + PDT*PTENDU(JROF,JLEV)
    ZVT1(JROF,JLEV)=ZVT1(JROF,JLEV) + PDT*PTENDV(JROF,JLEV)
    IF(LNHDYN) THEN
       ZDT1(JROF,JLEV)=ZDT1(JROF,JLEV) + PTENDD(JROF,JLEV)*PDT  
    ENDIF     
  ENDDO
ENDDO

!  ------------------------------------------------------------
!   2. CALCUL DE L'EVOLUTION DES GFL ( HYDROMETEORES et EXTRA-GFL ) 
!  ------------------------------------------------------------

! should be identical to what is in CPUTQY.

IF (LSLAG) THEN
  ! Increment PGFLT1 for non-advected GFL, PB1 for advected GFL.
  DO JGFL=1,NUMFLDS
    IF (YCOMP(JGFL)%LT1) THEN
      IF (YCOMP(JGFL)%LADV) THEN
        IPGFL=KPGFL(YCOMP(JGFL)%MP1)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PB1(JROF,KSLB1GFL9+IPGFL+JLEV-NFLSA)= &
             & PB1(JROF,KSLB1GFL9+IPGFL+JLEV-NFLSA) &
             & + PDT*PTENDGFL(JROF,JLEV,YCOMP(JGFL)%MP1)
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)= &
             & PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1) &
             & + PDT*PTENDGFL(JROF,JLEV,YCOMP(JGFL)%MP1)
          ENDDO
        ENDDO
      ENDIF
    ENDIF ! End of non-zero diabatic tendency for this GFL
  ENDDO
ELSE
  ! Increment PGFLT1.
  DO JGFL=1,NUMFLDS
    IF (YCOMP(JGFL)%LT1) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)= &
           & PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1) &
           & + PDT*PTENDGFL(JROF,JLEV,YCOMP(JGFL)%MP1)
        ENDDO
      ENDDO
    ENDIF  ! End of non-zero diabatic tendency for this GFL
  ENDDO
ENDIF

! ----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPUTQY_AROME',1,ZHOOK_HANDLE)
END SUBROUTINE CPUTQY_AROME
