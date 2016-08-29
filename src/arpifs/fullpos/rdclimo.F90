SUBROUTINE RDCLIMO(PFIELD,KGP,KFIELDS,KCOD,KLI)

!**** *RDCLIMO*  - READ OUTPUT CLIMATOLOGY

!     PURPOSE.
!     --------
!        Open output climatology files and read the needed fields
!        In case of a file ARPEGE, poles values are not read.

!**   INTERFACE.
!     ----------
!       *CALL* *RDCLIMO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        PFIELD : OUTPUT FIELDS ARRAY
!        KGP    : NUMBER OF OUTPUT POINTS
!        KFIELDS: NUMBER OF OUTPUT FIELDS
!        KCOD   : FIELDS CODES
!        KLI    : CLIMATOLOGY OPTION (1 => constant values ;
!                                     2 or 3 => monthly values)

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
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 IDATE(10)=time of the previous event ; LRFILAF
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 05-02-22 Change interface to SUPPDATE
!      R. El Khatib : 05-03-15 Cleanings
!      R. El Khatib 31-Aug-2012 new E-zone management
!      P.Marguinaud : Refactor using FPSELEZO
!      R. El Khatib 01-Aug-2013 remove LDMASK
!      P.Marguinaud : Change INI3WRFP arguments
!      R. El Khatib 25-Feb-2016 getfplun + local computation of filename
!      R. El Khatib 22-mar-2016 flexible climatology filename with SUFPCLIFNAME
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE FA_MOD   , ONLY : JD_SIZ   ,JD_MON
USE YOMFPC   , ONLY : CFPDOM   ,NFPDOM
USE YOMCT1   , ONLY : LRFILAF
USE YOMAFN   , ONLY : GFP_PHYDS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELD(KGP,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLI 
! IULFP    : logical unit number of output files
! IPTR     : pointer of each subdomain in the general output array
! ZREAL    : field read on a file ARPEGE(/ALADIN), 
!            including poles(/possible extension zone)
! CLLEC    : name of the frame of an output climate file

INTEGER(KIND=JPIM) :: IDATE(NFPDOM) ,IDATEFA(JD_SIZ), IULFP(NFPDOM)

REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:)

CHARACTER (LEN = 128) :: CLFPFN(NFPDOM)
CHARACTER (LEN = 16) :: CLLEC(NFPDOM)
CHARACTER (LEN = 16) :: CLNAME
CHARACTER (LEN = 1) :: CLCONF

LOGICAL :: LLCOSP
INTEGER(KIND=JPIM) :: IPTR(NFPDOM)

LOGICAL :: LLDYN
INTEGER(KIND=JPIM) :: IREC(NFPDOM), ISIZEG(NFPDOM), ISIZPK(NFPDOM)
INTEGER(KIND=JPIM) :: IFIELDST

INTEGER(KIND=JPIM) :: ILENZ, IREP, JD, JFLD
INTEGER(KIND=JPIM) :: IFXLAT, IFXLON ! number of latitudes & longitudes in file

LOGICAL :: LLFICP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ini1wrfp.intfb.h"
#include "getfplun.intfb.h"
#include "sufpclifname.intfb.h"
#include "openfpfa.intfb.h"
#include "fpselezo.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LHOOK) CALL DR_HOOK('RDCLIMO',0,ZHOOK_HANDLE)

LLCOSP=.FALSE.
CLCONF='0'
CALL INI1WRFP(CLCONF,LLCOSP,IFIELDST,IPTR,IREC,LLDYN,ISIZEG,ISIZPK)


!*       2. LOOP ON SUBDOMAINS
!           ------------------

CALL GETFPLUN(IULFP)
CALL SUFPCLIFNAME(CLFPFN,KDATE=IDATE)
IDATEFA(:)=HUGE(1_JPIM)

DO JD=1,NFPDOM

!*       2.1 OPEN AND CHECK FILE

  CLLEC (JD)='CLIM.'//TRIM(CFPDOM(JD))
  IDATEFA(JD_MON) = NMM(IDATE(JD))
  CALL OPENFPFA(JD,IULFP(JD),TRIM(CLFPFN(JD)),KLI,IDATEFA,LRFILAF,IFXLAT,IFXLON,LLFICP)

!*       2.4 READ FIELDS

  ILENZ=IFXLAT*IFXLON
  ALLOCATE(ZREAL(ILENZ))
  DO JFLD=1,KFIELDS

    CLNAME=GFP_PHYDS(KCOD(JFLD))%CLNAME

    WRITE(NULOUT,FMT='('' OUTPUT '',A16,&
     & '' READ FROM ARPEGE/ALADIN CLIMATE FILE '',A)') CLNAME, TRIM(CLFPFN(JD))

    CALL FACILE(IREP,IULFP(JD),CLNAME(1:4),1,CLNAME(5:16),ZREAL,.FALSE.)

    CALL FPSELEZO (JD, KGP, IFXLAT, IFXLON, LLFICP, IPTR (JD),&
                 & ZREAL, PFIELD (:,JFLD))

  ENDDO
  DEALLOCATE(ZREAL)

!*       2.5 CLOSE FILE

  CALL FAIRME(IREP,IULFP(JD),'UNKNOWN')

ENDDO

IF (LHOOK) CALL DR_HOOK('RDCLIMO',1,ZHOOK_HANDLE)
END SUBROUTINE RDCLIMO
