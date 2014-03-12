SUBROUTINE RDPXFA(PFIELDS,CDPREF,KLEV,CDSUFF,KFIELDS,KFILE)

!**** *RDPXFA*  - Read pre-processed fields from intermediate file PX... (Fullpos)
!                     Part of DM counterpart of SPECFITASM.

!     Purpose.
!     --------
!        To Read and distribute the horizontally pre-processed gridpoint fields 
!        that should be modified : after fit of orography or before being read by 
!        SUSPECADM (fit).
!        File will be closed at end of WRFPPX.

!**   Interface.
!     ----------
!        *CALL* *RDPXFA*

!        Explicit arguments :
!        --------------------

!            PFIELDS : gridpoint fields buffer
!            CDPREF  : prefix of field names to read
!            KLEV    : level  of field names to read
!            CDSUFF  : suffix of field names to read
!            KFIELDS : number of fields in buffer
!            KFILE   : identificator of the file to use

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation
!        Remark : while reading, the field may contain the poles ; 
!        the usual length of a pole row is NLOENG(1), but NDLON is a 
!        safer majorant. 

!     Externals.
!     ----------
!           OPENFA
!        Processor communication routines
!           DISGRID
!        DM environment setup routine

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 97-12-29

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Apr 2008  K. Yessad: use DISGRID instead of DISGRID_C + cleanings
!      R. El Khatib : 23-04-2010 use disgrid_mod
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMDIM   , ONLY : NDLON    ,NDGLG,  NDGUXG, NDLUXG, &
  & NDGUNG, NDLUNG
USE YEMDIM  , ONLY : NNOEXTZX  ,NNOEXTZY
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT0   , ONLY : LOUTPUT
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE YOMFPD   , ONLY : NCPLSIZE, NBITEXP, NBITMANT

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELDS(NGPTOT,KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KFIELDS) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDATEF(11)
REAL(KIND=JPRB) :: ZREALG((NDGLG+2)*NDLON), ZFIELD(NGPTOTG)
REAL(KIND=JPRB) :: ZBUF((NDGLG+2)*NDLON)
INTEGER(KIND=JPIM) :: IASPIO(KFIELDS),II,IJ,IPACK
INTEGER(KIND=JPIM) :: ILPRFU, ILSUFU, ILNOMU,IRANG,IB1PAR(20),IPOSEX
INTEGER (KIND=8), ALLOCATABLE :: IVALCO(:)
CHARACTER(LEN=16) :: CLNOMA

INTEGER(KIND=JPIM) :: IDEB, IFIELDS, IFIN, IINDEX, IREP, IUNTIN, JF, &
  & JNUM,ILONGA, IDGLG, IDLON, IPOS, INDEX
LOGICAL :: LLREADCOMPACT
REAL(KIND=JPRB) :: ZCHMID(4),Z1,Z2,Z3,Z4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "uncompact.h"
END INTERFACE

!     ------------------------------------------------------------------


#include "openfa.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDPXFA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

DO JF=1,KFIELDS
  IASPIO(JF)=MOD(JF-1,NSTRIN)+1
ENDDO
IFIELDS=0
DO JF=1,KFIELDS
  IF (IASPIO(JF) == MYPROC) THEN
    IFIELDS=IFIELDS+1
  ENDIF
ENDDO
IF (LOUTPUT) THEN
  WRITE(NULOUT,*) 'RDPXFA : IFIELDS = ',IFIELDS, ' IASPIO = '
  WRITE(NULOUT,'(15(1X,I4))') IASPIO
ENDIF

!*    2.    OPEN AND CHECK FILE.
!           --------------------

IF (MYPROC <= NSTRIN) THEN
  CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)

  !check weather this is a compressed frame file or not
  CALL LFILEC (IREP,IUNTIN,'CADRE-FRANKSCHMI',ZCHMID,4)
  IF (ZCHMID(1)==-2.0_JPRB) THEN
     LLREADCOMPACT=.TRUE.
  ELSE
     LLREADCOMPACT=.FALSE.
  ENDIF
ENDIF

!     3.    READ & SEND FIELDS
!           ------------------

DO JNUM=1,KFIELDS
  IF (IASPIO(JNUM) == MYPROC) THEN
    IF (LLREADCOMPACT) THEN
         CALL FANUMU (IUNTIN,IRANG)
         CALL FANFAR (IREP,IRANG,CDPREF(JNUM),KLEV(JNUM),CDSUFF(JNUM),CLNOMA,IB1PAR(6),&
              &         ILPRFU,ILSUFU,ILNOMU)
         CALL LFINFO (IREP,IUNTIN,CLNOMA(1:ILNOMU),ILONGA,IPOSEX)
         IF (.NOT. ALLOCATED(IVALCO))     ALLOCATE (IVALCO (ILONGA))
         CALL LFILEC (IREP,IUNTIN,CLNOMA(1:ILNOMU),IVALCO,ILONGA)
         ILONGA=ILONGA-2
         !attention le premier elelent sorti de lfilec n'est pas informatif (par ce que le
         !champs a C)tC) C)critC) par facile et rajoute une information en dC)but 
         CALL UNCOMPACT(ZBUF,NDGLG*NDLON,NBITEXP,NBITMANT,IVALCO(2:ILONGA))
         IPACK=0
         ZREALG=0.
         DO IJ=1,NDGLG
            DO II=1,NDLON
               IF ((IJ<=NCPLSIZE).OR.(IJ>=NDGLG-NCPLSIZE).OR.&
                    &(II<=NCPLSIZE).OR.(II>=NDLON-NCPLSIZE)) THEN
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
                       &+Z2*ZREALG((NDGLG-NCPLSIZE-1)*NDLON&
                       &+II)+Z3*ZREALG((IJ-1)*NDLON+NCPLSIZE)&
                       &+Z4*ZREALG((IJ-1)*NDLON+&
                       &NDLON-NCPLSIZE))&
                       &/(Z1+Z2+Z3+Z4) 
             ENDDO
         ENDDO
    ELSE
       CALL FACILE(IREP,IUNTIN,CDPREF(JNUM),KLEV(JNUM),CDSUFF(JNUM),&
        & ZREALG,.FALSE.)  
    ENDIF
    IDGLG=NDGLG-NNOEXTZY
    IDLON=NDLON-NNOEXTZX
    IPOS=1
    INDEX=IINDEX
    DO IJ=1,IDGLG
      DO II=1,IDLON
        ZFIELD(IPOS)=ZREALG(INDEX+II)
        IPOS=IPOS+1
      ENDDO
      INDEX=INDEX+NDLON
    ENDDO
    CALL DISGRID_SEND(1,ZFIELD(1),JNUM,PFIELDS(1,JNUM))
  ENDIF
ENDDO

!     4.    RECIEVE FIELDS
!           --------------

DO JNUM=1,KFIELDS
  IF (IASPIO(JNUM) /= MYPROC) THEN
    CALL DISGRID_RECV(IASPIO(JNUM),1,PFIELDS(1,JNUM),JNUM)
  ENDIF
ENDDO

!*    5.    CLOSE FILE
!           ----------

IF (MYPROC <= NSTRIN) THEN
  IF (LRFILAF) THEN
    CALL LFILAF(IREP,IUNTIN,.FALSE.)
  ENDIF
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDPXFA',1,ZHOOK_HANDLE)
END SUBROUTINE RDPXFA
