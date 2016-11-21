SUBROUTINE O2E_INITLONG(KCOBTYP, KCCDTYP, KHEADER, KHEADERL, KBODYEL)

!-------------------------------------------------------------
!  Objet : initialisation des longueurs du cma - meteofrance

!  Modifications 

!-------------------------------------------------------------
 
!-------------------------------------------------------------------
 
!  - 0 -  Declaration et initialisations des variables
!---------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NPILOT, NTEMP, &
 & NSCATT, NSATEM, NGTHR1, NGTHR2, NGTHRB 
USE YOMCMHDR, ONLY : NCM11DS, NCM11DL, NCMRLN, NCMIRLN, NCMHLN, &
 & NCMIHLN, NCMHFLN, NCMFHILN, NCMFHCLN, NCMOHILN, NCMBLN, &
 & NCMBILN, NCMBFL, NCMBFIL, NCMBRL, NCMBRIL, NCMBTL, NCMBTIL 
USE YOMCMA, ONLY : NO1DVSLV, NO1DVLV, NO1DVVA, NO1DVSLVA, NO1DVLVA, &
 & NO1DVVAA, NRESUPD , NODEPT, NMXCRL 

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KCOBTYP, KCCDTYP
INTEGER(KIND=JPIM), INTENT(OUT) :: KHEADER(NMXCRL), KHEADERL, KBODYEL
INTEGER(KIND=JPIM) :: ILOCOTF,ILOCOIF,ILOCOCF,ILOCOTO,ILOCOIO
INTEGER(KIND=JPIM) :: IWAGTF,IWAGIF,IWAGTE,IWAGIE,IWAGTO,IWAGIO
REAL(KIND=JPRD) :: ZHOOK_HANDLE


! definitions de la loco
!----------------------------
IF (LHOOK) CALL DR_HOOK('O2E_INITLONG',0,ZHOOK_HANDLE)
ILOCOTF = 42
ILOCOIF = 28
ILOCOCF = 8
ILOCOTO = 0
ILOCOIO = 0
if( KCOBTYP == NSATEM ) then
  if ((KCCDTYP == NGTHR1).or.(KCCDTYP == NGTHR2)) then  ! tovs
    ILOCOTO = NCM11DS-1 + NO1DVSLV + NO1DVLV*NO1DVVA + 16
    ILOCOIO = 2
  ELSEIF (KCCDTYP == NGTHRB) then
!x      ILOCOTO = 2 + 15 + 7 + NO1DVSLVA + NO1DVLVA*NO1DVVAA + 16
    ILOCOTO = 2 + 15 + 16 + NRESUPD
    ILOCOIO = 2
  endif
endif
KHEADERL = ILOCOTF + ILOCOTO


! definitions du wagon
!----------------------
IWAGTF = 20
IWAGIF = 8
IWAGTE = 3 + NRESUPD*(4+NODEPT)    ! exp = canari + incremental
IWAGIE = 1
IWAGTO = 0
IWAGIO = 0 
if (KCOBTYP == NSYNOP) then          ! obs
  IWAGTO = 2
  IWAGIO = 2
ELSEIF ((KCOBTYP == NAIREP).or.(KCOBTYP == NSATOB).or.(KCOBTYP == NDRIBU) &
   & .or.((KCOBTYP == NSATEM).and.(KCCDTYP /= NGTHRB))) then 
  IWAGTO = 1
  IWAGIO = 1
ELSEIF ((KCOBTYP == NTEMP).or.(KCOBTYP == NPILOT)) then
  IWAGTO = 5
  IWAGIO = 2
ELSEIF (KCOBTYP == NSCATT) then
  IWAGTO = 7
  IWAGIO = 1
ELSEIF ((KCOBTYP == NSATEM).and.(KCCDTYP == NGTHRB)) then
  IWAGTO = 4
  IWAGIO = 1
endif
KBODYEL = IWAGTF + IWAGTE + IWAGTO

! remplissage du header - gethead.F90
!------------------------------------------
IF (NCMRLN == 0 .AND. LHOOK) CALL DR_HOOK('O2E_INITLONG',1,ZHOOK_HANDLE)
IF (NCMRLN == 0) return
KHEADER(NCMRLN  ) = ILOCOTF + ILOCOTO  ! complete ensuite ?
KHEADER(NCMIRLN ) = ILOCOIF + ILOCOIO  ! partie I de l'obs
KHEADER(NCMHLN  ) = ILOCOTF + ILOCOTO  ! longueur totale loco
KHEADER(NCMIHLN ) = ILOCOIF + ILOCOIO  ! longueur partie integer loco
KHEADER(NCMHFLN ) = ILOCOTF            ! longueur partie fixe loco
KHEADER(NCMFHILN) = ILOCOIF            ! longueur partie fixe integer loco
KHEADER(NCMFHCLN) = ILOCOCF            ! longueur partie fixe caracteres loco
KHEADER(NCMOHILN) = ILOCOIO            ! longueur partie optionnelle integer loco
KHEADER(NCMBLN ) = IWAGTF + IWAGTE + IWAGTO    ! longueur totale du wagon
KHEADER(NCMBILN) = IWAGIF + IWAGIE + IWAGIO ! long. parties integer du wagon
KHEADER(NCMBFL ) = IWAGTF              ! longueur partie fixe du wagon
KHEADER(NCMBFIL) = IWAGIF              ! longueur partie fixe du wagon integer
KHEADER(NCMBRL ) = IWAGTE              ! longueur partie dep. de l'exp. 
KHEADER(NCMBRIL) = IWAGIE              ! longueur partie dep. de l'exp. integer
KHEADER(NCMBTL ) = IWAGTO              ! longueur partie dep. type obs
KHEADER(NCMBTIL) = IWAGIO              ! longueur partie dep. type obs integer

IF (LHOOK) CALL DR_HOOK('O2E_INITLONG',1,ZHOOK_HANDLE)
END        
