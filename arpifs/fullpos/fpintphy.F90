SUBROUTINE FPINTPHY(YDFPSUW,YDFPWSTD,KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,PROW,PBUF,KL0, &
 & KS0,KFPROMA,KFLDBUF,LDCLI,LDNIL,LDONE,KBLOCK)

!**** *FPINTPHY*  - FULL-POS horizontal interpolations of physical fields

!     PURPOSE.
!     --------
!        Performs horizontal interpolations or buffer transfers.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!         KASLB1   : size of interpolation buffer (core + halo)
!         KSLWIDE  : width of halo part of interpolation buffer
!         KFIELDS  : number of fields in row
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (nr13,7,9,15)
!         KS0      : indexes of a column from north to south (KS0 is supposed to 
!                    contains KL0, but extends over the whole halo height).
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         LDCLI    : .T. if the field is overwritten by the climatology
!         LDNIL    : .T. if the field is not interpolatable
!         KBLOCK   : current KFPROMA-sized block

!        OUTPUT:
!         LDONE    : .T. if the field has been interpolated
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       See below

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib  10-May-2005 %LLLSM replaced by mask index.
!      R. El Khatib  20-May-2005 NFPWIDE moved to YOMWFPDS
!      K. Yessad: 28-02-2007 DM-features optimisations in FULL-POS
!      K. Yessad (oct 2010): multi-linear interpolations.
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      P.Marguinaud (Oct 2014): Interpolation of PREP fields
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    ,ONLY : NULOUT

USE YOMAFN   , ONLY : GFP_PHYDS, NSFXMSK_BAS, NSFXMSK_CNT, RSFXUNDEF
USE PTRFP4   , ONLY : YRQGFP
USE YOMWFPB, ONLY : TFPWSTD, TFPSUW
USE YOMFPC   , ONLY : NFPINPHY ,NFPMASK  ,LFPML_STD,LFPML_LAN,LFPML_SEA,NFPSFXINT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPSUW),  INTENT(IN) :: YDFPSUW
TYPE (TFPWSTD),  INTENT(IN) :: YDFPWSTD
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLWIDE
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPEND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROW(KFPROMA,KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(KASLB1*KFLDBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KFPROMA,KSLWIDE+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KS0(KFPROMA,KSLWIDE*2) 
LOGICAL           ,INTENT(IN)    :: LDCLI(KFIELDS) 
LOGICAL           ,INTENT(IN)    :: LDNIL(KFIELDS) 
LOGICAL           ,INTENT(OUT)   :: LDONE(KFIELDS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOCK

!     ------------------------------------------------------------------

!     IDER   : Number of "boxes"  for each field (for "horizontal derivative")
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the
!              nearest point
!     IMASK  : mask for the interpolations :
!              0 = no mask
!              1 = land-sea mask
!              2 = sea mask
!     LLSKIP : logical mask for skipping interpolations.

LOGICAL :: LLSKIP(KFIELDS), LLINT(KFLDBUF)
LOGICAL :: LLMNMX(KFIELDS), LLMONO(KFIELDS)
LOGICAL :: LLDO(KFIELDS)
LOGICAL :: LLML
INTEGER(KIND=JPIM) :: IBOX(KGPEND), IDER(KFIELDS), IDMP(KFLDBUF)
INTEGER(KIND=JPIM) :: IMASK(KFIELDS)
INTEGER(KIND=JPIM) :: ISTB, IENB

INTEGER(KIND=JPIM) :: JF, ICOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpint12.intfb.h"
#include "fpint4.intfb.h"
#include "fpint4x.intfb.h"
#include "fpavg.intfb.h"
#include "fpnear.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPINTPHY',0,ZHOOK_HANDLE)
ASSOCIATE(NPSLSFX=>YDFPSUW%NPSLSFX, WSFXPS=>YDFPSUW%WSFXPS, SFXMSK=>YDFPSUW%SFXMSK, &
 & LWLAN12=>YDFPSUW%LWLAN12, LWLAN04=>YDFPSUW%LWLAN04, LWSEA12=>YDFPSUW%LWSEA12, &
 & LWSEA04=>YDFPSUW%LWSEA04, WLAN12=>YDFPSUW%WLAN12, WLAN04=>YDFPSUW%WLAN04, &
 & WLANML=>YDFPSUW%WLANML, WSEA12=>YDFPSUW%WSEA12, WSEA04=>YDFPSUW%WSEA04, &
 & WSEAML=>YDFPSUW%WSEAML, &
 & LWSTD12=>YDFPWSTD%LWSTD12, LWSTD04=>YDFPWSTD%LWSTD04, WSTD12=>YDFPWSTD%WSTD12, &
 & WSTD04=>YDFPWSTD%WSTD04, WSTDML=>YDFPWSTD%WSTDML)

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

DO JF=1,KFIELDS
  ICOD=YRQGFP%ICOD(JF)
  LLINT (JF)=.NOT.(LDCLI(JF).OR.LDNIL(JF))
  LLMONO(JF)=GFP_PHYDS(ICOD)%LLMON
  LLMNMX(JF)=(GFP_PHYDS(ICOD)%INTER == 0).OR.(NFPINPHY == 0)
  IF ((NSFXMSK_BAS+1 <= GFP_PHYDS(ICOD)%IMASK) .AND. (GFP_PHYDS(ICOD)%IMASK <= NSFXMSK_BAS+NSFXMSK_CNT)) THEN
! This is a PREP field
    IMASK (JF)=GFP_PHYDS(ICOD)%IMASK
  ELSE
    IMASK (JF)=MIN(GFP_PHYDS(ICOD)%IMASK,NFPMASK) ! a security
  ENDIF
  IDER  (JF)=1
ENDDO

IBOX(:)=1
IDMP(:)=0

ISTB=KFPROMA*(KBLOCK-1)+1
IENB=KFPROMA*(KBLOCK-1)+KGPEND-KGPST+1


!*       2. INTERPOLATIONS WITHOUT MASK
!           ---------------------------

! Fields that will be computed now :
DO JF=1,KFIELDS
  LLDO(JF)=(IMASK(JF) == 0) .AND. LLINT(JF)
ENDDO
DO JF=1,KFIELDS
  LLSKIP(JF)=.NOT.LLDO(JF)
ENDDO
LLML=LFPML_STD
IF (ANY(LLDO)) THEN
  IF (NFPINPHY == 12 .OR. (NFPINPHY == 0 .AND. LWSTD12)) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT12 STD is called'
    CALL FPINT12(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,LLMONO,IBOX,KL0,WSTD12(ISTB:IENB,1:12),WSTDML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSEIF (LWSTD04) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT4 STD is called'
    CALL FPINT4(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,IBOX,KL0,WSTD04(ISTB:IENB,1:4),WSTDML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSE
    CALL ABOR1('FPINTPHY: NO INTERPOLATOR FOUND - 0 !')
  ENDIF
ENDIF
! Signal FIRST event
DO JF=1,KFIELDS
  LDONE(JF)=LLDO(JF)
ENDDO


!*       3. INTERPOLATIONS WITH MASK
!           ------------------------

!*       3.1 INTERPOLATIONS WITH LAND(-SEA) MASK

! Fields that will be computed now : 
DO JF=1,KFIELDS
  LLDO(JF)=(IMASK(JF) == 1) .AND. LLINT(JF)
ENDDO
DO JF=1,KFIELDS
  LLSKIP(JF)=.NOT.LLDO(JF)
ENDDO
LLML=LFPML_LAN
IF (ANY(LLDO)) THEN
  IF ((NFPINPHY == 12 .OR. NFPINPHY == 0) .AND. LWLAN12) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT12 LAN is called'
    CALL FPINT12(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,LLMONO,IBOX,KL0,WLAN12(ISTB:IENB,1:12),WLANML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSEIF (LWLAN04) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT4 LAN is called'
    CALL FPINT4(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,IBOX,KL0,WLAN04(ISTB:IENB,1:4),WLANML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)  
  ELSEIF ((NFPINPHY == 12 .OR. NFPINPHY == 0) .AND. LWSTD12) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT12 STD is called'
    CALL FPINT12(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,LLMONO,IBOX,KL0,WSTD12(ISTB:IENB,1:12),WSTDML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSEIF (LWSTD04) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT4 STD is called'
    CALL FPINT4(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,IBOX,KL0,WSTD04(ISTB:IENB,1:4),WSTDML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)  
  ELSE
    CALL ABOR1('FPINTPHY: NO INTERPOLATOR FOUND - 1 !')
  ENDIF
ENDIF
! Signal SUPPLEMENTARY event
DO JF=1,KFIELDS
  LDONE(JF)=LDONE(JF).OR.LLDO(JF)
ENDDO

!*       3.2 INTERPOLATIONS WITH MASK SEA(-LAND) MASK

! Fields that will be computed now :
DO JF=1,KFIELDS
  LLDO(JF)=(IMASK(JF) == 2) .AND. LLINT(JF)
ENDDO
DO JF=1,KFIELDS
  LLSKIP(JF)=.NOT.LLDO(JF)
ENDDO
LLML=LFPML_SEA
IF (ANY(LLDO)) THEN
  IF (NFPINPHY == 12 .OR. (NFPINPHY == 0 .AND. LWSEA12)) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT12 SEA is called'
    CALL FPINT12(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,LLMONO,IBOX,KL0,WSEA12(ISTB:IENB,1:12),WSEAML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSEIF (LWSEA04) THEN
    IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT4 SEA is called'
    CALL FPINT4(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,IDER,IDMP, &
     & LLML,LLMNMX,IBOX,KL0,WSEA04(ISTB:IENB,1:4),WSEAML(ISTB:IENB,5:16),LLSKIP,PBUF,PROW)
  ELSE
    CALL ABOR1('FPINTPHY: NO INTERPOLATOR FOUND - 1 !')
  ENDIF
ENDIF
! Signal SUPPLEMENTARY event
DO JF=1,KFIELDS
  LDONE(JF)=LDONE(JF).OR.LLDO(JF)
ENDDO

!*       4.2 INTERPOLATIONS WITH SURFEX MASKS

! Fields that will be computed now :


DO JF=1,KFIELDS
  LLDO(JF)=(NSFXMSK_BAS+1 <= IMASK(JF)) .AND. (IMASK(JF) <= NSFXMSK_BAS+NSFXMSK_CNT).AND. LLINT(JF)
ENDDO
DO JF=1,KFIELDS
  LLSKIP(JF)=.NOT.LLDO(JF)
ENDDO

IF (ANY (LLDO)) THEN
  SELECT CASE (NFPSFXINT)
    CASE (0)
      IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPINT4 is called'
      CALL FPINT4X(KASLB1,KSLWIDE,KFIELDS,KGPST,KGPEND,KFPROMA,KFLDBUF,&
       & KL0,WSFXPS (ISTB:IENB,1:4,1:16),NPSLSFX,LLSKIP,PBUF,PROW,RSFXUNDEF)
    CASE (1)
      IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPAVG is called'
      CALL FPAVG(KASLB1,KSLWIDE,KFIELDS,NSFXMSK_CNT,KGPST,KGPEND,KFPROMA,KFLDBUF,IMASK-NSFXMSK_BAS,&
                &KS0,LLSKIP,PBUF,SFXMSK(:,:,KBLOCK),RSFXUNDEF,PROW)
    CASE (2)
      IF (KBLOCK==1) WRITE (NULOUT,*) ' FPINTPHY: FPNEAR is called'
      CALL FPNEAR(KASLB1,KSLWIDE,KFIELDS,NSFXMSK_CNT,KGPST,KGPEND,KFPROMA,KFLDBUF,IMASK-NSFXMSK_BAS,&
                 &KS0,LLSKIP,PBUF,SFXMSK(:,:,KBLOCK),RSFXUNDEF,PROW)
    CASE DEFAULT
      CALL ABOR1('FPINTPHY: NO INTERPOLATOR FOUND - 1 !')
  END SELECT
ENDIF

DO JF=1,KFIELDS
  LDONE(JF)=LDONE(JF).OR.LLDO(JF)
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPINTPHY',1,ZHOOK_HANDLE)
END SUBROUTINE FPINTPHY

