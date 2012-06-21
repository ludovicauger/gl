SUBROUTINE FPOSHOR(KDGSA,KDGEN,PBUF1,KAFPB,KSTALAT,CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,&
 & NDLON    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NPROMA  
USE YOMSC2   , ONLY : NFPWIDE
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND
USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,MILOS    ,&
 & MILONN   ,MILOSS   ,MWSTD    ,MWLSM    ,MWSTD4   ,MWLSM4   ,&
 & MWIC  
USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MFPGNXO  ,MFPGNYO
USE YOMFPC   , ONLY : NFPCLI   ,NFPINDYN ,NFPINPHY
USE YOMMP    , ONLY : NFPEXT   ,NFRSTLOFF
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPG   , ONLY : LFPOSHOR ,LFPOSBUF
USE YOMAFPB  , ONLY : AFPBUF   ,NSTAAFPB
USE YOMPFPB  , ONLY : GFPBUF   ,NSTAGFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB
USE YOMWFPB  , ONLY : WFPBUF   ,NSTAWFPB
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT

#ifdef DOC

!**** *FPOSHOR*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        PERFORM THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!        Computations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOSHOR*

!        EXPLICIT ARGUMENTS
!        --------------------

!     All dummy arguments are input ones.

!     PBUF1  : buffer 1 which contain the fields to interpolate
!     KAFPB  : horizontal dimension of a field in the buffer
!     KSTALAT: start adress of each latitude in rows
!     CDCONF : configuration of work
!              A <=> horizontal interpolations of vertically interpolated fields
!              P <=> horizontal interpolations of surface physical fields & fluxes
!              I <=> horizontal interpolations of model fields
!              G <=> horizontal interpolations of auxilary surface gridpoint fields

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        Calls SC2RDGFP,SC2WRGFP,FPINTDYN,FPINTPHY,FPGEO.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-01-03 R. El Khatib (fullpos aladin)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-10-13 R. El Khatib (rotation matrix includes possibly
!                                   the map factor)
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields)
!        Modified : 98-04-10 R. El Khatib (remove NITMFPP)
!        Modified : 98-03-18 R. El Khatib (interpolated orography)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0, LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE, LLPOLE in 'CALL FPSCAW'.
!        Modified : 98-08-28 R. El Khatib (adiabatic pp.)
!        Modified : 98-09-04 R. El Khatib (modernised handling of interpolations)
!        Modified : 98-09-26 G. Radnoti   (saving aux fields to buffe/workfile)
!        R. El Khatib : 98-10-07 Replace NFPROF by NFPSTART
!        D. Giard : 99-07-26 new management of bilinear interpolations
!        J. Boutahar: 2000-03-01:
!             - debugging bilinear interpolation
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!        R. El Khatib : 00-07-28 Specific configuration 'G' for auxcilary fields
!        R. El Khatib : 00-07-28 Vertical part moved in "lagged" part
!        R. El Khatib : 00-08-18 derived types
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     DUMMY (INPUT):
!     * configuration:
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPB 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF1(KAFPB*NFPBFIN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTALAT(KDGSA:KDGEN) 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
!     * scalar integers:
!     * control variables used only if LMESSP=.F.
!     * buffers to be interpolated:
!     * weights and indexes:
REAL(KIND=JPRB) :: ZWFP   (NFPROMA,NWFPOS+1)
INTEGER(KIND=JPIM) :: IBOX (NFPROMA)
INTEGER(KIND=JPIM) :: ILA  (NFPROMA)
INTEGER(KIND=JPIM) :: ILON (NFPROMA)
INTEGER(KIND=JPIM) :: ILOS (NFPROMA)
INTEGER(KIND=JPIM) :: ILONN(NFPROMA)
INTEGER(KIND=JPIM) :: ILOSS(NFPROMA)
INTEGER(KIND=JPIM) :: ICLAC(NFPROMA)
!     * output climatology and geometry:
REAL(KIND=JPRB) :: ZRFP   (NFPROMA,NRFPOS)
REAL(KIND=JPRB) :: ZNORDM(NFPROMA),ZNORDL(NFPROMA),Z1SGM2(NFPROMA)
!     * auxilary surface fields:
REAL(KIND=JPRB) :: ZAUX(NFPROMA,NFPVT0)
!     * output fields:
REAL(KIND=JPRB) :: ZROW(NFPROMA,NFPBFOUT)
!     * working arrays:
INTEGER(KIND=JPIM) :: IL1(NFPROMA,NFPWIDE+1)

!     Handling horizontal interpolations of physical fields : 
!     LLCLI=.T. if the field is overwritten by the climatology
!     LLNIL=.T. if the field cannot be "directly" interpolated
!     LLINT=.T. if the field is to be interpolated
!     IHINTS : number of times a field has been computed

!     IFPWIDEP : kind of interpolation for physical fields
!     IFPWIDE  : kind of interpolation for dynamical fields
!     IWLSM    : pointer for land-sea mask weights
!     IWSTDP   : pointer for standart weights for physical fields
!     IWSTD    : pointer for standart weights for dynamical fields

LOGICAL :: LLCLI(NFPBFOUT), LLNIL(NFPBFOUT), LLINT(NFPBFOUT)
INTEGER(KIND=JPIM) :: IHINTS(NFPBFOUT)

INTEGER(KIND=JPIM) :: IDIM1N, IDIM1X, IDIM2N, IDIM2X, IEND, IFPWIDEP, IWSTDP,  &
 & IFLDSIZB, IST, IWLSM, IWSTD, IFPWIDE, JBLOC, JFLD, JFP, IERR  

LOGICAL :: LLAUX    ! auxilary row at disposal
LOGICAL :: LLSUBROW ! At least one subrow exist => computation starts
LOGICAL :: LLINTER  ! .TRUE. if actual horizontal interpolation on physical fields
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpgeo.intfb.h"
#include "fpintdyn.intfb.h"
#include "fpintphy.intfb.h"
#include "fpnilphy.intfb.h"
#include "fpsampl.intfb.h"
#include "fpscaw.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LHOOK) CALL DR_HOOK('FPOSHOR',0,ZHOOK_HANDLE)
LLSUBROW=NFPBLOCS >= 1

IF (LLSUBROW) THEN

!       Size of a field in input buffers
  IFLDSIZB=KAFPB

  IDIM1N=1-NDLON
  IDIM1X=NDLON+NDLON
  IDIM2N=NDGSAL-NFPWIDE
  IDIM2X=NDGENL+NFPWIDE

!       Adiabatic/diabatic and quadratic/bilinear aspects 
  IF (LFPOSBUF) THEN
    IF ((LMPHYS.OR.LEPHYS).AND.LFPOSHOR) THEN
      IF (NFPINPHY == 4 .OR. NFPINPHY == 0) THEN
        IWSTDP=MWSTD4
        IWLSM=MWLSM4
        IFPWIDEP=1
      ELSE
        IWSTDP=MWSTD
        IWLSM=MWLSM
        IFPWIDEP=3
      ENDIF
    ELSE
      IF (NFPINPHY == 4 .OR. NFPINPHY == 0) THEN
        IWSTDP=MWSTD4
        IWLSM=MWSTD4
        IFPWIDEP=1
      ELSE
        IWSTDP=MWSTD
        IWLSM=MWSTD
        IFPWIDEP=3
      ENDIF
    ENDIF
    IF (NFPINDYN == 4 .OR. NFPINDYN == 0) THEN
      IWSTD=MWSTD4
      IFPWIDE=1
    ELSE
      IWSTD=MWSTD
      IFPWIDE=3
    ENDIF
  ELSE
    IWSTD=1
    IWLSM=1
    IWSTDP=1
    IFPWIDEP=NFPWIDE
    IFPWIDE=NFPWIDE
  ENDIF
  IF (IFPWIDEP > NFPWIDE) THEN
    CALL ABOR1('FPOSHOR INTERNAL ERROR : IFPWIDEP > NFPWIDE')
  ENDIF
  IF (IFPWIDE > NFPWIDE) THEN
    CALL ABOR1('FPOSHOR INTERNAL ERROR : IFPWIDE > NFPWIDE')
  ENDIF

  LLAUX = CDCONF=='P' .AND. NFPVT0 > 0

ENDIF

!     ------------------------------------------------------------------

!*       2. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

CALL GSTATS(1911,0)
DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

!        2.1 READ WEIGHTS AND INDEXES 

  IF (NWFPOS > 0) THEN

    CALL SC2RDGFP(NFPROMA,NWFPOS,WFPBUF,NSTAWFPB(JBLOC),IST,IEND,ZWFP)

    IF (MILA > 0) THEN
      DO JFP=IST,IEND
        ILA(JFP)=INT(ZWFP(JFP,MILA))
      ENDDO
    ENDIF
    IF (MILON > 0) THEN
      DO JFP=IST,IEND
        ILON (JFP)=INT(ZWFP(JFP,MILON))
      ENDDO
    ENDIF
    IF (MILOS > 0) THEN
      DO JFP=IST,IEND
        ILOS (JFP)=INT(ZWFP(JFP,MILOS))
      ENDDO
    ENDIF
    IF (MILONN > 0) THEN
      DO JFP=IST,IEND
        ILONN(JFP)=INT(ZWFP(JFP,MILONN))
      ENDDO
    ENDIF
    IF (MILOSS > 0) THEN
      DO JFP=IST,IEND
        ILOSS(JFP)=INT(ZWFP(JFP,MILOSS))
      ENDDO
    ENDIF
    IF (MBOX > 0) THEN
      DO JFP=IST,IEND
        IBOX(JFP)=INT(ZWFP(JFP,MBOX))
      ENDDO
    ENDIF

    IF (MWIC > 0) THEN
      DO JFP=IST,IEND
        ICLAC(JFP)=INT(ZWFP(JFP,MWIC))
      ENDDO
    ENDIF
  ENDIF

!        2.2 READ OUTPUT GEOMETRY AND CLIMATOLOGY

  IF (NRFPOS > 0) THEN

    CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(JBLOC),IST,IEND,ZRFP)

    IF (MFPGMO > 0) THEN
      DO JFP=IST,IEND
        Z1SGM2(JFP)=1.0_JPRB/(ZRFP(JFP,MFPGMO)**2)
      ENDDO
    ENDIF
    IF (MFPGNXO > 0.AND.MFPGNYO > 0) THEN
      DO JFP=IST,IEND
        ZNORDM(JFP)=ZRFP(JFP,MFPGNYO)
        ZNORDL(JFP)=ZRFP(JFP,MFPGNXO)
      ENDDO
    ENDIF

  ENDIF

!        2.3 READ AUXILARY FIELDS

  IF (LLAUX) THEN
    CALL SC2RDGFP(NFPROMA,NFPVT0,GFPBUF,NSTAGFPB(JBLOC),IST,IEND,ZAUX)
  ENDIF

!        2.3 COMPUTE OUTPUT POINTS

!        2.3.2 INTERPOLATIONS FOR FIELDS OF FPBUF1.

  CALL FPSCAW(NFRSTLOFF,NPROMA,NFPROMA,IST,IEND,KDGSA,KDGEN,IDIM1N,IDIM1X, &
   & IDIM2N,IDIM2X,NDLUNG,NDLUXG,NDGUNG,NDGUXG,NFPBFIN,KSTALAT,NFPEXT, &
   & NFPWIDE,1,ILONN,ILON,ILOS,ILOSS,ILA,IL1,JBLOC)  

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

    IF (LFPOSHOR) THEN

!     Interpolate fields :  
      CALL FPINTDYN(NFPBFOUT,KAFPB,IST,IEND,ZROW,ZWFP(1,IWSTD),PBUF1,IL1, &
       & NFPROMA,NFPBFIN,IFLDSIZB,IBOX,IFPWIDE)  

!     Corrections afer interpolations : 
      CALL FPCORDYN(NFPBFOUT,IST,IEND,ZROW,NFPROMA)

!     Go to output geometry : 
      CALL FPGEO(IST,IEND,NFPROMA,ZNORDL,ZNORDM,Z1SGM2,NFPBFOUT,ZROW,CDCONF)

    ELSE

!     Sampling on all fields : 
      LLCLI(:)=.FALSE.
      LLINT(:)=.FALSE.
      CALL FPSAMPL(NFPBFOUT,IST,IEND,NFPROMA,IFLDSIZB,KAFPB,NFPBFIN,PBUF1, &
       & ZROW,ZWFP(1,IWSTD),IL1,IFPWIDE,LLCLI,LLINT)  

    ENDIF

    SELECT CASE (CDCONF)
    CASE ('I')
!       Store intermediate results
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,AFPBUF,NSTAAFPB(JBLOC),IST,IEND,ZROW)
    CASE DEFAULT
!       Store current results
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZROW)
    END SELECT

  ELSE

    LLCLI (:)=.FALSE.
    LLNIL (:)=.FALSE.
    LLINT (:)=.FALSE.

!   Overwrite constant fields with climatology : 
    IF (NFPCLI > 0) THEN
      CALL FPCLIPHY(NFPBFOUT,IST,IEND,ZROW,NFPROMA,LLCLI,ZRFP,NRFPOS)
    ENDIF

!   Compute pronostic fields : 
    IF (LFPOSHOR) THEN
!     Compute fields that cannot be interpolated : 
      LLINTER=NFPINPHY > 0
      CALL FPNILPHY(NFPBFOUT,IST,IEND,ZROW,NFPROMA,LLNIL,ZAUX,NFPVT0,LLINTER)
!     Interpolate fields :  
      CALL FPINTPHY(NFPBFOUT,KAFPB,IST,IEND,ZROW,ZWFP(1,IWSTDP), &
       & ZWFP(1,IWLSM),PBUF1,IL1,NFPROMA,NFPBFIN,IFLDSIZB,IFPWIDEP,LLCLI, &
       & LLNIL,LLINT)  
    ELSE
!     Sampling : 
      CALL FPSAMPL(NFPBFOUT,IST,IEND,NFPROMA,IFLDSIZB,KAFPB,NFPBFIN,PBUF1, &
       & ZROW,ZWFP(1,IWSTDP),IL1,IFPWIDEP,LLCLI,LLINT)  
    ENDIF

!   Corrections after interpolations or climatology usage : 
    IF (LFPOSHOR.OR.NFPCLI > 0) THEN
      CALL FPCORPHY(IST,IEND,NFPROMA,NFPBFOUT,ZROW,NFPVT0,ZAUX,ICLAC,NRFPOS, &
       & ZRFP,LLAUX)  
    ENDIF

!   Go to output geometry
    IF (LFPOSHOR) THEN
      CALL FPGEO(IST,IEND,NFPROMA,ZNORDL,ZNORDM,Z1SGM2,NFPBFOUT,ZROW,CDCONF)
    ENDIF

!   Check that all fields have been computed once and only once : 
    IERR=0
    DO JFLD=1,NFPBFOUT
      IHINTS(JFLD)=0
      IF (LLCLI(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
      IF (LLNIL(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
      IF (LLINT(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
      IF (IHINTS(JFLD) > 1) IERR=1 
    ENDDO
    IF (IERR == 1) CALL ABOR1('FPOSHOR : INTERNAL ERROR ON IHINTS')

    SELECT CASE (CDCONF)
    CASE ('G')
!       Store auxilary results
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,GFPBUF,NSTAGFPB(JBLOC),IST,IEND,ZROW)
    CASE DEFAULT
!       Store current results
      CALL SC2WRGFP(NFPROMA,NFPBFOUT,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZROW)
    END SELECT 

  ENDIF

ENDDO
CALL GSTATS(1911,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPOSHOR',1,ZHOOK_HANDLE)
END SUBROUTINE FPOSHOR
