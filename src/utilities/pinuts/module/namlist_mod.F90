MODULE NAMLIST

! Version 2011.2408 by JD GRIL

!RJ #include "mykind.h"

USE PARKIND1, ONLY : JPIM, JPRB
USE NEW_TYPES, ONLY : RANGE_SS, WUV, VALOUTEGGX, TRUNC
USE STRING_CONVERT, ONLY : I2STR, SUBNCHAR_RANGE, STR_WILDEQ
USE CONSTANTES_STANDART, ONLY : LENCH, LENNF, CVIDE, CWNDU, CWNDL, CVNTU, CVNTL, CPUDP, &
 & CPVDP, CZONL, CMER8, CMER5, CPITP, C5INT, C8INT, CVDIR, CSTAR, CFORM, FPI
USE DEBUG_MOD, ONLY : FREE_FILEID
USE EGGANGLES, ONLY :  ANGLE_DOMAIN, LOLAD 
USE EGGPACK, ONLY : NBPTS 
USE STRING_CONVERT, ONLY : NAME_FILE
USE EGGX_TOOLS, ONLY: MAX_INDEXES, TRUNCA

IMPLICIT NONE

CONTAINS

SUBROUTINE CHLVREQ(C,L,TAB)
CHARACTER(LEN=LENCH), DIMENSION(:), INTENT(IN)           :: C
INTEGER(KIND=JPIM), DIMENSION(:,:), INTENT(IN)           :: L
CHARACTER(LEN=LENCH), DIMENSION(:), POINTER              :: TAB

INTEGER(KIND=JPIM)                             :: S, I  
INTEGER(KIND=JPIM), DIMENSION(1_JPIM:SIZE(C))  :: MSK
INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE    :: TMPMSK 
! Creation d'un vecteur a partir des index des champs choisis en namelist (TABCH)
MSK=(/ (I,I=1_JPIM,SIZE(C)) /)
! Les elements vides du tableau de namelist TABCH ont leur index mis a -1
WHERE (C(:) == CVIDE)
  MSK = -1_JPIM
END WHERE
! Nombre de champs decrits
S=COUNT(MSK(:) /= -1_JPIM)
! Creation du tableau TMPMSK des index de TABCH (namelist) utilises
ALLOCATE(TMPMSK(1_JPIM:S))
TMPMSK(1_JPIM:)=PACK(MSK(:),MSK(:) /= -1_JPIM)
DO I=1_JPIM,S
  ! Pour chaque champ C on traite la maj des niveaux decrits dans L
  CALL MAJTABLVL(C(TMPMSK(I)),PACK(L(:,TMPMSK(I)),L(:,TMPMSK(I)) /= -1_JPIM),TAB)
END DO
DEALLOCATE(TMPMSK)
END SUBROUTINE CHLVREQ

SUBROUTINE MAJTABLVL(C,TL,TAB)
! Mise a jour des wildcards "*" (level)
CHARACTER(LEN=LENCH), INTENT(IN)                         :: C
INTEGER(KIND=JPIM), DIMENSION(:), INTENT(IN)             :: TL    
CHARACTER(LEN=LENCH), DIMENSION(:), POINTER              :: TAB

INTEGER(KIND=JPIM)                              :: I, SI
CHARACTER(LEN=LENCH), DIMENSION(:), ALLOCATABLE :: T, TMP
TYPE(RANGE_SS)                                  :: RG

!infos sur les index/taille des wildcards consecutifs "*" pour determiner les niveaux a "matcher" en accord avec TL
RG = SUBNCHAR_RANGE(C,CSTAR)
! nombre de niveaux decrits pour le champ C dans TL
SI = SIZE(TL)
IF ((RG%IS /= 0_JPIM).AND.(SI /= 0_JPIM)) THEN ! Wildcards et niveaux decrits dans TL
  ALLOCATE(T(1_JPIM:SI)) ! Remplacement des wildcards par les SI niveaux pour former SI champs 
  DO I=1_JPIM,SI
    ! valeur du niveau justifiee a droite dans la zone "wildcard" et completee a gauche par des 0
    T(I)=C(1_JPIM:RG%IS-1_JPIM) // I2STR((10_JPIM**RG%L)+TL(I),RG%L) // C(RG%IE+1_JPIM:LENCH) 
  END DO
ELSE 
  ! 3 cas : 
  ! pas de niveau pas de wildcard de niveau (*) : 1 champ (sans *)
  ! pas de wilcard de niveau (*) et SI niveaux  : 1 champ (sans *) on ne tient pas compte des L decrits
  ! wilcard de niveau (*) et pas de niveaux decrits : 1 champs (avec *) : tout les niveaux possibles
  ALLOCATE(T(1_JPIM))
  ! T(1_JPIM)=STR_REPCHAR(C,CSTAR,CINTR)
  T(1_JPIM)=C 
END IF
SI=SIZE(T) ! mise a jours de la taille effective des elements a ajouter 
IF (.NOT.ASSOCIATED(TAB)) THEN ! premiere fois ou on cree le tableau de champs final
  ALLOCATE(TAB(1_JPIM:SI))
ELSE ! il existe deja
  ALLOCATE(TMP(1_JPIM:SIZE(TAB))) 
  TMP = TAB
  DEALLOCATE(TAB) ! on le detruit
  NULLIFY(TAB)
  ALLOCATE(TAB(1_JPIM:SIZE(TMP)+SI)) ! et on le recree, on l'augmente de SI
  TAB(1_JPIM:SIZE(TMP))=TMP(1_JPIM:) ! on y remet les valeurs qu'il pouvait avoir
  DEALLOCATE(TMP)     
END IF
TAB(SIZE(TAB)-SI+1_JPIM:)=T(1_JPIM:) ! on y ajoute les nouvelles
DEALLOCATE(T)
END SUBROUTINE MAJTABLVL

SUBROUTINE SELECTED_FIELD(DISPO,ESPER,POSIB)
! Creation du tableau POSIB (possibles) a partir du tableau des "desires" ESPER
! et des disponibles DISPO dans le fichier en remplacant les wildcards texte (?) 
! et niveaux qui peuvent  rester (*) (dans ce cas tous) par les champs disponibles
CHARACTER(LEN=LENCH), DIMENSION(:), INTENT(IN)          :: DISPO, ESPER
CHARACTER(LEN=LENCH), DIMENSION(:), POINTER             :: POSIB  

CHARACTER(LEN=LENCH), DIMENSION(:), ALLOCATABLE :: TPOS, TMP
INTEGER(KIND=JPIM)                              :: SE, SI, I, J       

ALLOCATE(TMP(1_JPIM:SIZE(DISPO)))
TMP = DISPO       
SE  = SIZE(ESPER)
DO I=1_JPIM,SE
  DO J=1_JPIM,SIZE(TMP)
    IF (STR_WILDEQ(TMP(J),ESPER(I))) THEN
      IF (.NOT.ASSOCIATED(POSIB)) THEN
        ALLOCATE(POSIB(1_JPIM))
      ELSE 
        ALLOCATE(TPOS(1_JPIM:SIZE(POSIB)))
        TPOS=POSIB
        DEALLOCATE(POSIB)
        NULLIFY(POSIB)
        ALLOCATE(POSIB(1_JPIM:SIZE(TPOS)+1_JPIM))
        POSIB(1_JPIM:SIZE(TPOS))=TPOS(1_JPIM:)
        DEALLOCATE(TPOS)
      END IF
      POSIB(SIZE(POSIB))=TMP(J)
      TMP(J) = CVIDE
    END IF
  END DO
  SI=COUNT(TMP(:) /= CVIDE)
  ALLOCATE(TPOS(1_JPIM:SI))
  TPOS(:)=PACK(TMP(:),TMP(:) /= CVIDE)
  DEALLOCATE(TMP)
  ALLOCATE(TMP(1_JPIM:SI))
  TMP=TPOS
  DEALLOCATE(TPOS)
END DO
IF (ALLOCATED(TMP)) DEALLOCATE(TMP)
IF (ALLOCATED(TPOS)) DEALLOCATE(TPOS)
END SUBROUTINE SELECTED_FIELD

SUBROUTINE FIELD_SELECTOR(DISPO,C,L,SELEC)
CHARACTER(LEN=LENCH), DIMENSION(:), INTENT(IN)           :: DISPO, C
INTEGER(KIND=JPIM), DIMENSION(:,:), INTENT(IN)           :: L
CHARACTER(LEN=LENCH), DIMENSION(:), POINTER              :: SELEC

CHARACTER(LEN=LENCH), DIMENSION(:), POINTER     :: TABCH
CHARACTER(LEN=LENCH), DIMENSION(:), ALLOCATABLE :: TAB   

! On verifi bien que les pointeurs soient "disassocies et nullifies" 
NULLIFY(TABCH)
IF (ASSOCIATED(SELEC)) THEN
  DEALLOCATE(SELEC)
ENDIF
NULLIFY(SELEC)
! Recuperation des champs a partir des niveaux L decrits
CALL CHLVREQ(C,L,TABCH)
IF (ASSOCIATED(TABCH)) THEN
  ALLOCATE(TAB(SIZE(TABCH)))
  TAB = TABCH
  DEALLOCATE(TABCH)
ELSE
  ALLOCATE(TAB(0_JPIM))
ENDIF
NULLIFY(TABCH)
! Creation du tableau SELEC (selectionnes) a partir du tableau des "desires" TAB
! et des disponibles DISPO dans le fichier. 
CALL SELECTED_FIELD(DISPO,TAB,SELEC)
DEALLOCATE(TAB)
END SUBROUTINE FIELD_SELECTOR

SUBROUTINE CHK_WIND_FIELD(WF)
CHARACTER(LEN=LENCH),DIMENSION(:),INTENT(INOUT)          :: WF

INTEGER(KIND=JPIM)                             :: D, I

WHERE((INDEX(WF(:),CWNDU) == 0_JPIM).AND.(INDEX(WF(:),CWNDL) == 0_JPIM).AND. &
 & (INDEX(WF(:),CVNTU) == 0_JPIM).AND.(INDEX(WF(:),CVNTL) == 0_JPIM))
  WF = CVIDE
END WHERE
DO I=1_JPIM, SIZE(WF)
  IF (WF(I) /= CVIDE) THEN
    D=INDEX(WF(I),CPUDP)
    IF (D /= 0_JPIM) WF(I)(D:D+2_JPIM) = CPITP
    D=INDEX(WF(I),CPVDP)
    IF (D /= 0_JPIM) WF(I)(D:D+2_JPIM) = CPITP 
    D=INDEX(WF(I),CZONL)
    IF (D /= 0_JPIM) WF(I)(D:D+4_JPIM) = C5INT
    D=INDEX(WF(I),CMER8)
    IF (D /= 0_JPIM) WF(I)(D:D+7_JPIM) = C8INT
    D=INDEX(WF(I),CMER5)
    IF (D /= 0_JPIM) WF(I)(D:D+4_JPIM) = C5INT
  END IF
END DO
END SUBROUTINE CHK_WIND_FIELD

FUNCTION UV_WIND(ILOW) RESULT (UV)
CHARACTER(LEN=LENCH),DIMENSION(:),INTENT(IN)             :: ILOW
TYPE(WUV),DIMENSION(SIZE(ILOW)/2_JPIM)                   :: UV

INTEGER(KIND=JPIM)                             :: I, J, H, E, D
CHARACTER(LEN=LENCH),DIMENSION(SIZE(ILOW))     :: LOW

LOW        = ILOW
UV(:)%NAME = CVIDE
UV(:)%U    = CVIDE
UV(:)%V    = CVIDE 
J=1_JPIM
OK : DO I=1_JPIM,SIZE(LOW)
  D=INDEX(LOW(I),CPUDP)
  IF (D /= 0_JPIM) THEN
    TU : DO H=1_JPIM,SIZE(LOW)
      IF (LOW(H)==LOW(I)(1_JPIM:D)//CVDIR//LOW(I)(D+2_JPIM:)) THEN                  
        UV(J)%NAME(1_JPIM:) = LOW(I)(1_JPIM:D)//LOW(I)(D+3_JPIM:)
        UV(J)%U(1_JPIM:) = LOW(I)
        UV(J)%V(1_JPIM:) = LOW(H)
        J = J+1_JPIM
        LOW(H) = CVIDE
        CYCLE OK
      END IF
    END DO TU
    LOW(I)=CVIDE
    CYCLE OK
  END IF
  D=INDEX(LOW(I),CZONL)
  IF (D /= 0_JPIM) THEN
    ZU : DO H=1_JPIM,SIZE(LOW)
      E=INDEX(LOW(H),LOW(I)(1_JPIM:D-1_JPIM)//CMER5)
      IF (E /= 0_JPIM) THEN
        UV(J)%V(1_JPIM:) = LOW(I)(1_JPIM:D-1_JPIM)//CMER5//LOW(H)(D+5_JPIM:) 
        UV(J)%NAME(1_JPIM:) = LOW(I)(1_JPIM:D-1_JPIM)//LOW(I)(D+5_JPIM:)
        UV(J)%U(1_JPIM:) = LOW(I)
        LOW(H)=CVIDE
        J = J+1_JPIM
        CYCLE OK
      END IF
    END DO ZU
    LOW(I) = CVIDE
    CYCLE OK
  END IF
  LOW(I) = CVIDE
END DO OK
END FUNCTION UV_WIND

INTEGER(KIND=JPIM) FUNCTION OUT_NAM(C,DIOEG)
CHARACTER(LEN=LENNF)                                     :: C
TYPE(VALOUTEGGX),INTENT(IN)                              :: DIOEG

TYPE(VALOUTEGGX)                               :: DOEG
INTEGER(KIND=JPIM)                             :: OU, IR 
CHARACTER(LEN=3_JPIM)                          :: CTY  
TYPE(TRUNC)                                    :: TRCQ, TRCL
TYPE(NBPTS)                                    :: NBP_CIE, NBP

DOEG=DIOEG
OU = 6_JPIM
OU = FREE_FILEID(OU+1)
IF (DOEG%VAREGG%PARAP%NROTEQ < 0_JPIM) THEN
  CTY="NEW"
ELSE
  CTY="OLD"
END IF
NBP%ONX = DOEG%VAREGG%INDICES%NDLUX-DOEG%VAREGG%INDICES%NDLUN+1_JPIM
NBP%ONY = DOEG%VAREGG%INDICES%NDGUX-DOEG%VAREGG%INDICES%NDGUN+1_JPIM
NBP_CIE = MAX_INDEXES(NBP) ! on recalcule NDLON, NDGL pour 11 points d'extention 
! au cas ou ils ne soient pas dans DIOEG
TRCQ     = TRUNCA(NBP_CIE,"q")
TRCL     = TRUNCA(NBP_CIE,"l")
DOEG%VAREGG%PARAG%REF = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%REF),FPI(),'-+','D')
DOEG%VAREGG%PARAG%CEN = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%CEN),FPI(),'-+','D')
DOEG%VAREGG%PARAG%SW  = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%SW),FPI(),'-+','D')
DOEG%VAREGG%PARAG%NE  = ANGLE_DOMAIN(LOLAD(DOEG%VAREGG%PARAG%NE),FPI(),'-+','D')
OPEN(OU,FILE='NAM.'// CTY // '.' // NAME_FILE(C),FORM=CFORM,IOSTAT=IR)
IF (IR == 0_JPIM) THEN
  WRITE(OU,*) " &NAML"
  WRITE(OU,*) "  NROTEQ     = ",DOEG%VAREGG%PARAP%NROTEQ,","
  WRITE(OU,*) "  REF%LON    = ",DOEG%VAREGG%PARAG%REF%LON,","
  WRITE(OU,*) "  REF%LAT    = ",DOEG%VAREGG%PARAG%REF%LAT,","
  WRITE(OU,*) "  CENTER%LON = ",DOEG%VAREGG%PARAG%CEN%LON,","
  WRITE(OU,*) "  CENTER%LAT = ",DOEG%VAREGG%PARAG%CEN%LAT,","
  WRITE(OU,*) "  SW%LON     = ",DOEG%VAREGG%PARAG%SW%LON,","
  WRITE(OU,*) "  SW%LAT     = ",DOEG%VAREGG%PARAG%SW%LAT,","
  WRITE(OU,*) "  NE%LON     = ",DOEG%VAREGG%PARAG%NE%LON,","
  WRITE(OU,*) "  NE%LAT     = ",DOEG%VAREGG%PARAG%NE%LAT,","
  WRITE(OU,*) "  ERPK       = ",DOEG%VAREGG%PARAP%ERPK,","
  WRITE(OU,*) "  PDL%ONX    = ",DOEG%VAREGG%PARAG%EDEL%ONX,","
  WRITE(OU,*) "  PDL%ONY    = ",DOEG%VAREGG%PARAG%EDEL%ONY,","
  WRITE(OU,*) "  KGIVO      = ",DOEG%VAREGG%PARAP%NGIVO,","
  WRITE(OU,*) "  KSOTRP     = ",DOEG%VAREGG%PARAP%NSOTRP,","
  WRITE(OU,*) "  NDLUN      = ",DOEG%VAREGG%INDICES%NDLUN,","

  WRITE(OU,*) "  NDLUX      = ",DOEG%VAREGG%INDICES%NDLUX,","
  WRITE(OU,*) "  NDGUN      = ",DOEG%VAREGG%INDICES%NDGUN,","
  WRITE(OU,*) "  NDGUX      = ",DOEG%VAREGG%INDICES%NDGUX,","
  WRITE(OU,*) "  NDLON      = ",NBP_CIE%ONX,","
  WRITE(OU,*) "  NDGL       = ",NBP_CIE%ONY,","
  WRITE(OU,*) "  NMSMAX_Q   = ",TRCQ%NMSMAX,","
  WRITE(OU,*) "  NSMAX_Q    = ",TRCQ%NSMAX,","
  WRITE(OU,*) "  NMSMAX_L   = ",TRCL%NMSMAX,","
  WRITE(OU,*) "  NSMAX_L    = ",TRCL%NSMAX,","
  WRITE(OU,*) " /"
  CLOSE(OU,IOSTAT=IR)
  IF (IR == 0_JPIM) THEN
    WRITE (*,*) '==> CREATE :' //'NAM.'// CTY // '.' // NAME_FILE(C)
  ELSE
    WRITE (*,*) '==> ERROR (',IR,') WHEN CLOSE :' //'NAM.'// CTY // '.' // NAME_FILE(C) 
  ENDIF
ELSE
  WRITE (*,*) '==> ERROR (',IR,') WHEN CREATE :' //'NAM.'// CTY // '.' // NAME_FILE(C)
ENDIF
OUT_NAM = IR   
END FUNCTION OUT_NAM

END MODULE NAMLIST

