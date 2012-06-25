MODULE FONCTIONS_TFL
  ! ***********************************************************************************************
  !                                DOCUMENTATION
  ! *********************************************************************************************** 

  ! <date>25/11/03</date>
  ! <author>F. Crépin</author>

  ! Compilation : utiliser GMKPACK

  ! Objet : <subject> Contient des fonctions de transformations spectrales/physiques.</subject>

  ! ***********************************************************************************************
  !                                FIN DE DOCUMENTATION
  ! ***********************************************************************************************


USE CONSTANTES
USE PARKIND1, ONLY : JPIM, JPRB
!USE TPM_DISTR 
IMPLICIT NONE

CONTAINS 

  SUBROUTINE trans_init(NTRONC,NSPEC2,NGPTOT,NLOEN,NDGL,NDIM0G,KMU)
    INTERFACE
#include "setup_trans0.h"
#include "setup_trans.h"
#include "trans_inq.h"
    END INTERFACE
    ! arguments de la procédure
    INTEGER :: NSPEC2,NGPTOT,NTRONC
    INTEGER ::NDGL
    INTEGER :: NLOEN(NDGL) 
    INTEGER(KIND=JPIM)::NDIM0G(0:NTRONC)
    REAL(KIND=JPRB), DIMENSION(NDGL) :: KMU
    ! définition des variables locales
    INTEGER(KIND=JPIM)::NUMP
    INTEGER(KIND=JPIM),POINTER::MYMS(:),NASM0(:)

    !****************************
    ! Transformation : initialisation
    !****************************
    !ALLOCATE(NDIM0G(0:NTRONC))
    ALLOCATE(MYMS(NTRONC+1)) !variable suivant la troncature utilisée, ici pour T63
    ALLOCATE(NASM0(0:NTRONC))
    MYMS(:)=0
    NDIM0G(:)=0
    NASM0(:)=0

    ! initialisation générale
    WRITE(81,*) 'initialisation générale'
    CALL SETUP_TRANS0(KPRTRW=1,LDMPOFF=.TRUE.)
    ! initialisation pour T298
    WRITE(81,*) 'initialisation T298'
    CALL SETUP_TRANS(KSMAX=NTRONC,KDGL=NDGL, KLOEN=NLOEN)

    ! récupération des infos sur la transformation
    WRITE(81,*) 'recuperation information sur transformation'
    CALL TRANS_INQ(KSPEC2=NSPEC2,KGPTOT=NGPTOT,KNUMP=NUMP,KMYMS=MYMS(:),&
         KASM0=NASM0(0:),KDIM0G=NDIM0G(0:),PMU=KMU(:))
    WRITE(81,*) "NSPEC2=",NSPEC2
    WRITE(81,*) "NGPTOT=",NGPTOT

  END SUBROUTINE trans_init

  SUBROUTINE REORDO(NSPEC2,NTRONC,NGPTOT,KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL,NDIM0G)
    INTEGER :: NTRONC,NGPTOT,NSPEC2
    LOGICAL, INTENT(IN) :: LD_FILE_TO_MODEL
    INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV
    REAL(KIND=JPRB), INTENT(INOUT) :: PSPFILE(KFLEV,NGPTOT),PSPBUF(KFLEV,NSPEC2)
    INTEGER(KIND=JPIM)::NDIM0G(0:NTRONC)
    !     LOCAL INTEGER SCALARS
    INTEGER(KIND=JPIM) :: II, IM, ISP, JLEV, JM, JN


    !     ------------------------------------------------------------------

    !*       1.   Rearrange spectral data structure 
    !             ---------------------------------


    DO JLEV=1,KFLEV
       II=0
       DO JN=0,NTRONC
          IF (LD_FILE_TO_MODEL) THEN
             DO JM=-JN,JN
                IM=ABS(JM)
                IF (JM < 0) THEN
                   ISP=NDIM0G(IM)+(JN-IM)*2 +1
                ELSE
                   ISP=NDIM0G(IM)+(JN-IM)*2
                ENDIF
                II = II + 1
                PSPBUF(JLEV,ISP)=PSPFILE(JLEV,II)
                IF (JM == 0) THEN
                   PSPBUF(JLEV,ISP+1)=0._JPRB
                ENDIF
             ENDDO
          ELSE
             DO JM=-JN,JN
                IM=ABS(JM)
                IF (JM < 0) THEN
                   ISP=NDIM0G(IM)+(JN-IM)*2 +1
                ELSE
                   ISP=NDIM0G(IM)+(JN-IM)*2
                ENDIF
                II = II + 1
                PSPFILE(JLEV,II)=PSPBUF(JLEV,ISP)
             ENDDO
          ENDIF
       ENDDO
    ENDDO
    !     ------------------------------------------------------------------

    RETURN

  END SUBROUTINE REORDO

  SUBROUTINE INITIALISE_NVALUE(NVALUE,NMAX)
    ! arguments de la subroutine
    INTEGER,               INTENT(IN)    :: NMAX
    INTEGER, DIMENSION(:), INTENT(INOUT) :: NVALUE
    ! variables locales
    INTEGER :: JEXT,JN,IC  

    IC=1
    DO JEXT=1,NMAX+1
       DO JN=JEXT-1,NMAX
          NVALUE(IC  )=JN
          NVALUE(IC+1)=JN
          IC=IC+2
       ENDDO
    ENDDO
  END SUBROUTINE INITIALISE_NVALUE

  FUNCTION RLAPDI(JN)
    REAL(KIND=JPRB) :: RLAPDI
    INTEGER :: JN

    IF (JN == 0) THEN 
       RLAPDI=0._JPRB
    ELSE
       RLAPDI=-REAL((JN*(JN+1)))/(RA*RA)
    ENDIF

  END FUNCTION RLAPDI

  FUNCTION RLAPIN(JN)
    REAL(KIND=JPRB) :: RLAPIN
    INTEGER :: JN

    IF (JN == 0) THEN 
       RLAPIN=0._JPRB
    ELSE
       RLAPIN=-(RA*RA)/REAL(JN*(JN+1))
    ENDIF

  END FUNCTION RLAPIN

END MODULE FONCTIONS_TFL
