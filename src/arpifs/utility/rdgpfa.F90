SUBROUTINE RDGPFA(KUNTIN,CDFIELD,KDEB2,KFIN,KINDEX,PFIELDBUF,&
 & K1,K2,KPTR,CDFILE,CDGROUP,LDABORT)  

!**** *RDGPFA*  - Read a gridpoint fields from *FA*

!     Purpose.
!     --------
!           To read a gridpoint field from a file Arpege/Aladin
!           Mandatory abort or replace missing field by 0.

!**   Interface.
!     ----------
!        *CALL* *RDGPFA(...)*

!        Explicit arguments : KUNTIN - file unit number
!        ------------------   CDFIELD - field name
!                             KDEB2 - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KINDEX  - start index to read from fields in file
!                             PFIELDBUF - output array
!                             K1 - first index (for prints)
!                             K2 - second index (for prints)
!                             K2=0 if size(shape(generic group))=1
!                             KPTR - pointer in model buffer (for prints)
!                             CDFILE - file stamp (for prints)
!                             CDGROUP - field group name (for prints)
!                             LDABORT - .TRUE. to abort is file is missing

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FACILE - read ARPEGE file
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 97-12-02 (From SUGRIDA)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDLON, NDGUNG, NDGUXG, NDLUNG, NDLUXG
USE YEMDIM   , ONLY : NNOEXTZX, NNOEXTZY
USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMFPD   , ONLY : NCPLSIZE, NBITEXP, NBITMANT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KUNTIN 
CHARACTER         ,INTENT(IN)    :: CDFIELD*(*) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDEB2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KINDEX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELDBUF(NGPTOTG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K1 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPTR 
CHARACTER         ,INTENT(IN)    :: CDFILE*(*) 
CHARACTER         ,INTENT(IN)    :: CDGROUP*(*) 
LOGICAL           ,INTENT(IN)    :: LDABORT 
REAL(KIND=JPRB) :: ZREALG(NDLON*(NDGLG+2))
INTEGER(KIND=JPIM) :: IB1PAR(20),ILPRFU, ILSUFU, ILNOMU,IPACK
INTEGER(KIND=JPIM) :: II,IJ,ILONGA,IPOSEX
INTEGER (KIND=8), ALLOCATABLE :: IVALCO(:)
INTEGER(KIND=JPIM) :: ILEN, INDEX, IPOS, IREP, IROF, JGL, JLON,IRANG, &
 & IDLON, IDGLG, IFIN, IDEB2
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=16) :: CLNOMA
REAL(KIND=JPRB) :: ZBUF(NDLON*NDGLG+2*NDLON)
LOGICAL :: LLREADCOMPACT
REAL(KIND=JPRB) :: ZCHMID(4),Z1,Z2,Z3,Z4

INTERFACE
#include "uncompact.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDGPFA',0,ZHOOK_HANDLE)
CALL LFINFO(IREP,KUNTIN,CDFIELD,ILEN,IPOS)

IF(NNOEXTZY > 0 .OR. NNOEXTZX > 0) THEN
  IDEB2=NDGUNG
  IFIN=NDGUXG
  IDLON=NDLUXG-NDLUNG+1
  IDGLG=NDGUXG-NDGUNG+1
ELSE
  IDEB2=KDEB2
  IFIN=KFIN
  IDLON=NDLON
  IDGLG=NDGLG
ENDIF

IF (ILEN > 0) THEN
  !check weather this is a compressed frame file or not
  CALL LFILEC (IREP,KUNTIN,'CADRE-FRANKSCHMI',ZCHMID,4)
  IF (ZCHMID(1)==-2.0_JPRB) THEN
     LLREADCOMPACT=.TRUE.
  ELSE
     LLREADCOMPACT=.FALSE.
  ENDIF

  IF (LLREADCOMPACT) THEN
       
         CALL FANUMU (KUNTIN,IRANG)
         CALL FANFAR (IREP,IRANG,CDFIELD(1:4),1,CDFIELD(5:),CLNOMA,IB1PAR(6),&
              &         ILPRFU,ILSUFU,ILNOMU)
         
         CALL LFINFO (IREP,KUNTIN,CLNOMA(1:ILNOMU),ILONGA,IPOSEX)
         IF (ILONGA<1) THEN
         ENDIF
         IF (.NOT. ALLOCATED(IVALCO))     ALLOCATE (IVALCO (ILONGA))
         CALL LFILEC (IREP,KUNTIN,CLNOMA(1:ILNOMU),IVALCO,ILONGA)
         ILONGA=ILONGA-2
         !attention le premier elelent sorti de lfilec n'est pas informatif (par ce que le
         !champs a C)tC) C)critC) par facile et rajoute une information en dC)but 
         CALL UNCOMPACT(ZBUF,NGPTOTG,NBITEXP,NBITMANT,IVALCO(2:ILONGA))
         IPACK=0
         ZREALG=0.
         DO IJ=1,NDGLG
            DO II=1,NDLON
               IF ((IJ<=NCPLSIZE).OR.(IJ>=NDGLG-NCPLSIZE).OR.(II<=NCPLSIZE).OR.&
                    &(II>=NDLON-NCPLSIZE)) THEN
                  IPACK=IPACK+1
                  ZREALG((IJ-1)*NDLON+II)=ZBUF(IPACK)
               ENDIF
            ENDDO
         ENDDO
         DO IJ=NCPLSIZE+1,NDGLG-NCPLSIZE-1
            DO II=NCPLSIZE+1,NDLON-NCPLSIZE-1
               Z1=1.0/(IJ-NCPLSIZE)
                  Z2=1.0/(NDGLG-NCPLSIZE-IJ)
                  Z3=1.0/(II-NCPLSIZE)
                  Z4=1.0/(NDLON-NCPLSIZE-II)
                  ZREALG((IJ-1)*NDLON+II)=&
                       &(Z1*ZREALG((NCPLSIZE-1)*NDLON+II)&
                       &+Z2*ZREALG((NDGLG-NCPLSIZE-1)*NDLON+II)&
                       &+Z3*ZREALG((IJ-1)*NDLON+NCPLSIZE)&
                       &+Z4*ZREALG((IJ-1)*NDLON+NDLON-NCPLSIZE))&
                       &/(Z1+Z2+Z3+Z4) 
             ENDDO
         ENDDO
         
  ELSE
    CALL FACILE(IREP,KUNTIN,CDFIELD(1:4),1,CDFIELD(5:),ZREALG,.FALSE.)
  ENDIF

  IROF=1
  INDEX=KINDEX
  DO JGL=IDEB2,IFIN
    DO JLON=1,NLOENG(JGL)
      PFIELDBUF(IROF) = ZREALG(INDEX+JLON)
      IROF=IROF+1
    ENDDO
!    INDEX=INDEX+NLOENG(JGL)
    INDEX=INDEX+NDLON
  ENDDO
  IF (K2 == 0) THEN
!         size(shape(generic group))=1
    WRITE(NULOUT,'(2X,A,'' READ FROM '',A,'' FILE INTO '',&
     & A,1X,I2.2,1X,I3.3)') &
     & CDFIELD,CDFILE,CDGROUP,K1,KPTR  
  ELSE
!         size(shape(generic group))=2
    WRITE(NULOUT,'(2X,A,'' READ FROM '',A,'' FILE INTO '',&
     & A,1X,I2.2,1X,I2.2,1X,I3.3)')&
     & CDFIELD,CDFILE,CDGROUP,K1,K2,KPTR  
  ENDIF
ELSEIF(.NOT.LDABORT) THEN
  PFIELDBUF(:)=0.0_JPRB
  IF (K2 == 0) THEN
!         size(shape(generic group))=1
    WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,&
     & '' FILE => SET TO 0. INTO '',&
     & A,1X,I2.2,1X,I3.3)') &
     & CDFIELD,CDFILE,CDGROUP,K1,KPTR  
  ELSE
!         size(shape(generic group))=2
    WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,&
     & '' FILE => SET TO 0. INTO '',&
     & A,1X,I2.2,1X,I2.2,1X,I3.3)') &
     & CDFIELD,CDFILE,CDGROUP,K1,K2,KPTR  
  ENDIF
ELSE
  WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,'' FILE '')') CDFIELD,CDFILE
  CALL ABOR1('RDGPFA : ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDGPFA',1,ZHOOK_HANDLE)
END SUBROUTINE RDGPFA
