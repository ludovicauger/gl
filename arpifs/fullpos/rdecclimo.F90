SUBROUTINE RDECCLIMO(PFIELD,KGP,KFIELDS,KCOD,KLI)

!**** *RDCLIMO*  - READ OUTPUT CLIMATOLOGY

!     PURPOSE.
!     --------
!        Open output climatology files and read the needed fields

!**   INTERFACE.
!     ----------
!       *CALL* *RDECCLIMO*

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
!      Nils Wedi
!      ORIGINAL : 95-12-15

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 05-03-15 Cleanings
!      T. Wilhelmsson 11-01-24 Switch to GRIB_API
!      R. El Khatib : 01-Aug-2013 Remove LDMASK
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE PARFPOS  , ONLY : JPOSLEN
USE YOMFPC   , ONLY : CFPDOM, NFPDOM
USE YOMFPD   , ONLY : NLAT
USE YOMFPG   , ONLY : NFPRGRI, NFPHTYP
USE YOMRIP0  , ONLY : NINDAT
USE YOMAFN   , ONLY : GFP_LSM, GFP_GFIS, GFP_PHYDS
USE GRIB_API_INTERFACE, ONLY : IGRIB_OPEN_FILE, JPGRIB_SUCCESS, JPGRIB_END_OF_FILE, &
 & IGRIB_NEW_FROM_FILE, IGRIB_GET_VALUE, IGRIB_RELEASE, IGRIB_CLOSE_FILE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELD(KGP,KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOD(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLI 

!     ------------------------------------------------------------------

CHARACTER(LEN=15+JPOSLEN) :: CLFPFN(2)
CHARACTER(LEN=2)          :: CLMONTH(2)
REAL(KIND=JPRB) :: ZREAL(KGP)
INTEGER(KIND=JPIM) :: ILONS(NLAT(1))
INTEGER(KIND=JPIM) :: IFLD, IJOUR, ILEN, IMM1, IMM2, IGRIB
INTEGER(KIND=JPIM) :: IPARAM, IRET, IUNITGG, J, JD, JFLD, JGL, JJ  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fcttim.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDECCLIMO',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       2. LOOP ON SUBDOMAINS
!           ------------------

DO JD=1,NFPDOM

!*       2.1 OPEN FILE

  ILEN=INDEX(CFPDOM(JD)//' ',' ')-1
  IF (KLI <= 2) THEN
    CLFPFN(1)='const.clim.'//CFPDOM(JD)(1:ILEN)
  ELSEIF (KLI == 3) THEN
    IMM1=NMM(NINDAT)
    IJOUR=NDD(NINDAT)
    WRITE(CLMONTH(1),FMT='(I2.2)') IMM1
    IF (IJOUR <= 15) THEN
      IMM2=IMM1-1
    ELSE
      IMM2=IMM1+1
    ENDIF
    IF (IMM2 == 13) THEN
      IMM2=1
    ELSEIF (IMM2 == 0) THEN
      IMM2=12
    ENDIF
    WRITE(CLMONTH(2),FMT='(I2.2)') IMM2
    CLFPFN(1)='const.clim.'//CFPDOM(JD)(1:ILEN)//'.m'//CLMONTH(1)
    CLFPFN(2)='const.clim.'//CFPDOM(JD)(1:ILEN)//'.m'//CLMONTH(2)
    CALL ABOR1 ('RDECCLIMO : KLI=3 NOT FULLY IMPLEMENTED')
  ENDIF

  CALL IGRIB_OPEN_FILE(IUNITGG,CLFPFN(JD),'r')
  WRITE(NULOUT,*) 'READ FROM CLIMATE FILE ',CLFPFN(JD)

!*       2.2 READ FIELDS

  FIELD_LOOP: DO JFLD=1,KFIELDS

    CALL IGRIB_NEW_FROM_FILE(IUNITGG,IGRIB,IRET)
    IF(IRET /= JPGRIB_SUCCESS) THEN
      WRITE(NULOUT,'(A,I2)')'RDECCLIMO: IGRIB_NEW_FROM_FILE FAILED, IRET=',IRET
      CALL ABOR1('RDECCLIMO: PROBLEM IN IGRIB_NEW_FROM_FILE')
    ELSEIF(IRET == JPGRIB_END_OF_FILE) THEN
      EXIT FIELD_LOOP
    ENDIF
    CALL GSTATS(1703,0)
    CALL IGRIB_GET_VALUE(IGRIB,'values',ZREAL)
    CALL GSTATS(1703,1)

    CALL IGRIB_GET_VALUE(IGRIB,'paramId',IPARAM)
    DO JJ=1,KFIELDS
      IF( GFP_PHYDS(KCOD(JJ))%IGRIB == IPARAM) IFLD=JJ
    ENDDO

    IF (IPARAM /= GFP_LSM%IGRIB .AND. IPARAM /= GFP_GFIS%IGRIB) THEN
      WRITE(NULOUT,*) 'CLIMATE FIELD NOT USED ... ',IPARAM
      CYCLE
    ELSE
      WRITE(NULOUT,*) 'PARAMETER ',IPARAM,' READ FROM CLIMATE ','FILE'
    ENDIF

!   *     2.3    CHECK PARAMETER.

    IF(NFPHTYP /= 0) THEN
      CALL IGRIB_GET_VALUE(IGRIB,'pl',ILONS)
      DO JGL=1,NLAT(1)
        IF(NFPRGRI(JGL) /= ILONS(JGL)) THEN
          WRITE(NULOUT,*) ' INCONSISTENT REDUCED GRID'
          WRITE(NULOUT,*) ' IN MODEL ',(NFPRGRI(J),J=1,NLAT(1))
          WRITE(NULOUT,*) ' IN FILE  ',(ILONS(J),J=1,NLAT(1))
          CALL ABOR1('RDECCLIMO')
        ENDIF
      ENDDO
    ENDIF

    IF (IPARAM == GFP_LSM%IGRIB) THEN
      DO J=1,KGP
        ZREAL(J)=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZREAL(J)-0.5_JPRB))
      ENDDO
    ENDIF

    PFIELD(:,IFLD)=ZREAL(:)

  ENDDO FIELD_LOOP

!*       2.4 CLOSE FILE

  CALL IGRIB_RELEASE(IGRIB)
  CALL IGRIB_CLOSE_FILE(IUNITGG)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDECCLIMO',1,ZHOOK_HANDLE)
END SUBROUTINE RDECCLIMO
