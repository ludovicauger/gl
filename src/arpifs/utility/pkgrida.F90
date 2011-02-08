SUBROUTINE PKGRIDA (KFIELDG,YD_PGPBUF,KFLDPTP)

!**** *PKGRIDA*  - PACK GRIDPOINT DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model gridpoint fields by writing to, then reading from a
!         file ARPEGE
!        In DM version : Fields are distributed between the processors ; 
!        Each processor performs its own loop on fields to write & read back
!        on a local file.

!**   INTERFACE.
!     ----------
!       *CALL* *PKGRIDA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFIELDG   - number of fields to pack
!        PGPBUF    - memory buffer (used in case of no real IO)
!        KFLDPTP   - field pointers for extraction (initialized up to KFIELDG)

!        IMPLICIT ARGUMENTS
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
!        ORIGINAL : 95-07-18
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code
!        Modified : 98-02-11 R. El Khatib Restructuration & actual DM version
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - ZREALG does not contain polar values any longer, and non polar
!            values are stored from its element 1.
!          - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!        Modified : 98-12-31 R. El Khatib Additive arguments to NEWFA
!        Modified : 99-07-21 R. El Khatib less arguments to NEWFA
!    R. El Khatib : 99-12-28 remove poles rows
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!    R. El Khatib : 01-03-16 No I/O in packing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     Apr 2008  K. Yessad: use DISGRID instead of DISGRID_C + cleanings
!    R. El Khatib : 01-Apr-2010 Overhead reduction
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NSCRTCH
USE YOMOP    , ONLY : CNMCA
USE YOMCT0   , ONLY : NPROC 
USE YOMMP    , ONLY : MYPROC
USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE GRIDPOINT_BUFFERS_MIX , ONLY : gridpoint_buffer
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE DISGRID_MOD,  ONLY : DISGRID_SEND, DISGRID_RECV

IMPLICIT NONE

TYPE(GRIDPOINT_BUFFER),INTENT(INOUT) :: YD_PGPBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDPTP(YD_PGPBUF%IFIELDS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: JPFAOVRSZ=2

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZREALG(:,:),ZREALL(:,:), ZGPP(:,:)

REAL(KIND=JPRB) :: ZVALCO(NGPTOTG+JPFAOVRSZ)

INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: IEND, IFIELDS, IPCT, IREP, IST, JROC, ICH
INTEGER(KIND=JPIM) :: JF, JKGLO, JROF,INBARI, INOMA, ILONGA

CHARACTER(LEN=16) :: CLSCRTCH, CLNOMA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     IFIELDS  : Number of fields packed by MYPROC
!     ZREALG   : global array of fields
!     ZREALL   : local  array of fields
!     ZGPP     : local gridpoint buffer

!     ------------------------------------------------------------------

#include "sumpioh.intfb.h"
#include "incgpf.intfb.h"
#include "sc2rdg.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PKGRIDA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.1 DISTRIBUTE FIELDS
!            -----------------

CALL SUMPIOH(KFIELDG,NPROC,NPROC,INFD,IFLDOFF)
ICH=1

!*       1.3 PACK DATA THROUGH WRITE AND READ
!            --------------------------------

ALLOCATE(ZGPP(NPROMA,YD_PGPBUF%IFIELDS))
ALLOCATE(ZREALL(NGPTOT,KFIELDG))

!*       1.3.1 Extract all fields to pack and send those I do not pack

IST=1
IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YD_PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JF=1,KFIELDG
    DO JROF=IST,IEND
      ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,KFLDPTP(JF))
    ENDDO
  ENDDO
ENDDO

DO JROC=1,NPROC
  IF (INFD(JROC) > 0 .AND. JROC /= MYPROC) THEN
    IST=IFLDOFF(JROC)+1
    IEND=IFLDOFF(JROC)+INFD(JROC)
    CALL DIWRGRID_SEND(JROC,INFD(JROC),ZREALL(:,IST:IEND),ICH)
  ENDIF
ENDDO

!*       1.3.2 Receive, pack and send back the fields I pack

IFIELDS=INFD(MYPROC)
IF (IFIELDS > 0) THEN
  ALLOCATE(ZREALG(NGPTOTG,IFIELDS))
  IST=IFLDOFF(MYPROC)+1
  IEND=IFLDOFF(MYPROC)+IFIELDS
  CALL DIWRGRID_RECV(IFIELDS,ZREALL(:,IST:IEND),ICH,ZREALG)
  CALL FANOUV(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,INBARI,&
   & CNMCA)  
  DO JF=1,IFIELDS
    CALL FACOND(IREP,NSCRTCH,'S',0,'FIELD',ZREALG(1,JF),.FALSE.,CLNOMA,INOMA,&
     & ZVALCO,ILONGA)  
    CALL FADECO(IREP,NSCRTCH,'S',0,'FIELD',.FALSE.,CLNOMA,INOMA,ZVALCO,&
     & ILONGA,ZREALG(1,JF))  
  ENDDO
  CALL FAIRNO(IREP,NSCRTCH,'DELETE')
  CALL DISGRID_SEND(IFIELDS,ZREALG,ICH,ZREALL(:,IST:IEND))
  DEALLOCATE(ZREALG)
ENDIF


!*       1.3.3 Receive fields I have not packed and include back all fields

DO JROC=1,NPROC
  IF (INFD(JROC) > 0 .AND. JROC /= MYPROC) THEN
    IST=IFLDOFF(JROC)+1
    IEND=IFLDOFF(JROC)+INFD(JROC)
    CALL DISGRID_RECV(JROC,INFD(JROC),ZREALL(:,IST:IEND),ICH)
  ENDIF
ENDDO

CALL INCGPF(KFIELDG,YD_PGPBUF,KFLDPTP,1,ZREALL)

DEALLOCATE(ZGPP)
DEALLOCATE(ZREALL)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PKGRIDA',1,ZHOOK_HANDLE)
END SUBROUTINE PKGRIDA
