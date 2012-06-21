SUBROUTINE FPFILTER

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT
USE YOMDIM   , ONLY : NSMAX    ,NCMAX    ,NTMAX,   NUMP
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPMAT
USE YOMLFI   , ONLY : NIMES    ,NFACTD
USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *FPFILTER*  - COMPUTE MATRIXES FOR POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the filtering matrixes for the post-processing of
!        derivatives

!**   INTERFACE.
!     ----------
!       *CALL* *FPFILTER*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None.

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        D. Giard : 94-12-22  gestion des fichiers de matrices
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     CLDICO  : name of a record on matrix LFI file
!     ZDICOLU : dilat./contract. matrix elements related to a zonal wave number
!     ZDICO   : same as ZDICOLU, overdimensioned up to the nearest odd number
!     ZSPECT  : vector in the spectral work sphere
!     ZSPECC  : vector in the spectral geographical sphere
!     ZFILTC  : filtered vector in the spectral geographical sphere

CHARACTER (LEN = 16) ::  CLDICO
REAL(KIND=JPRB) :: ZSPECT(2*((NTMAX+1)/2)+1,NSMAX+1)
REAL(KIND=JPRB) :: ZSPECC(2*((NCMAX+1)/2)+1,NSMAX+1)
REAL(KIND=JPRB) :: ZFILTC(2*((NCMAX+1)/2)+1,NSMAX+1)
REAL(KIND=JPRB) :: ZDICO(2*((NCMAX+1)/2)+1,2*((NTMAX+1)/2)+1)
REAL(KIND=JPRB) :: ZDICOLU((NTMAX+1)*(NCMAX+1))

INTEGER(KIND=JPIM) :: ICMXSUR, ICRANGE, INAR, INARI, IND, IOS,&
 & IREP, ISF, ISM, ISRANGE, ITMXSUR, ITRANGE, &
 & JC, JDOM, JF, JM, JMLOC, JN, &
 & JT  

LOGICAL :: LLEX, LLOP, LLOPEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mxmaop.intfb.h"

!     ------------------------------------------------------------------

!*       1.    COMPUTE FILTERING MATRIXES
!              --------------------------

!*    1.1   Allocate matrixes arrays

IF (LHOOK) CALL DR_HOOK('FPFILTER',0,ZHOOK_HANDLE)
ALLOCATE(RFPMAT((NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6,NFPDOM))
WRITE(NULOUT,9990) 'RFPMAT   ',SIZE(RFPMAT),SHAPE(RFPMAT)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!*    1.2   Open matrixes LFI files and compute dimensions

IREP=0
INARI=0
INAR=NTMAX+1
INQUIRE(FILE='MATDILA',IOSTAT=IOS,EXIST=LLEX,OPENED=LLOP)
LLOPEN= IOS == 0.AND. LLEX .AND. LLOP
IF (.NOT.LLOPEN) THEN
  CALL LFIAFM(IREP,NULDILA,NFACTD)
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','OLD',.TRUE.,&
   & .FALSE.,NIMES,INAR,INARI)  
  CALL LFIAFM(IREP,NULCONT,NFACTD)
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','OLD',.TRUE.,&
   & .FALSE.,NIMES,INAR,INARI)  
ELSE
  CALL LFIPOS(IREP,NULDILA)
  CALL LFIPOS(IREP,NULCONT)
ENDIF

ICMXSUR=2*((NCMAX+1)/2)+1
ITMXSUR=2*((NTMAX+1)/2)+1

!*    1.3   Compute filtering matrixes for each zonal wavenumber

DO JMLOC=1,NUMP

  JM=MYMS(JMLOC)

  ISRANGE=NSMAX+1-JM
  ITRANGE=NTMAX+1-JM
  ICRANGE=NCMAX+1-JM
  IF (JM == 0) WRITE (CLDICO,'(A,I5.4)') 'WNUM 0000'
  IF (JM > 0) WRITE (CLDICO,'(A,I5.4)') 'WNUM',JM

!*    1.3.1   Canonical injection into the geographical sphere

  DO JF=1,ISRANGE
    DO JN=JM,NTMAX
      ZSPECT(JN+1-JM,JF)=0.0_JPRB
    ENDDO
    ZSPECT(JF,JF)=1.0_JPRB
  ENDDO

  CALL LFILEC(IREP,NULDILA,CLDICO,ZDICOLU,ITRANGE*ICRANGE)

  IND=-ICRANGE
  DO JT=1,ITRANGE
    IND=IND+ICRANGE
    DO JC=1,ICRANGE
      ZDICO(JC,JT)=ZDICOLU(IND+JC)
    ENDDO
  ENDDO

  CALL MXMAOP(ZDICO,1,ICMXSUR,ZSPECT,1,ITMXSUR,ZSPECC,1,ICMXSUR,&
   & ICRANGE,ITRANGE,ISRANGE)  

!*    1.3.2   Computation of filtering matrix for each subdomain

  CALL LFILEC(IREP,NULCONT,CLDICO,ZDICOLU,ITRANGE*ICRANGE)

  IND=-ICRANGE
  DO JT=1,ITRANGE
    IND=IND+ICRANGE
    DO JC=1,ICRANGE
      ZDICO(JC,JT)=ZDICOLU(IND+JC)
    ENDDO
  ENDDO

  DO JDOM=1,NFPDOM
    IF (NFMAX(JDOM) < NCMAX) THEN
      DO JF=1,ISRANGE
        DO JN=JM,NCMAX
          ZFILTC(JN+1-JM,JF)=ZSPECC(JN+1-JM,JF)*RFPFIL(JN,JDOM)
        ENDDO
      ENDDO

      CALL MXMAOP(ZDICO,ICMXSUR,1,ZFILTC,1,ICMXSUR,ZSPECT,1,&
       & ITMXSUR,ITRANGE,ICRANGE,ISRANGE)  

      ISM=(NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6 &
       & -(NSMAX+1-JM)*(NSMAX+2-JM)*(2*NSMAX+3-2*JM)/6  
      DO JF=1,ISRANGE
        ISF=ISM+(ISRANGE)*(JF-1)
        DO JN=JM,NSMAX
          RFPMAT(ISF+JN+1-JM,JDOM)=MIN(1.0_JPRB,MAX(-1.0_JPRB,ZSPECT(JN+1-JM,JF)))
        ENDDO
      ENDDO

    ENDIF
  ENDDO

ENDDO

IF (.NOT.LLOPEN) THEN
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF

IF (LHOOK) CALL DR_HOOK('FPFILTER',1,ZHOOK_HANDLE)
END SUBROUTINE FPFILTER
