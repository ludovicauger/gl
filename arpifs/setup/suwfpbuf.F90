SUBROUTINE SUWFPBUF(KLA,KLON,KLONN,KLOS,KLOSS,&
                    &PDLAT,PDLO,PDLO1,PDLO2,PDLO3)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC    ,LARPEGEF
USE YOMAFN   , ONLY : CNLSM    ,CNST
USE YOMFPC   , ONLY : NFPDOM   ,NFPCLI
USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGSAFPH ,NDGENFPH ,NPROMA
USE YOMLEG   , ONLY : RLATIG
USE YOMFPG   , ONLY : NFPRGPG  ,NFPRGPL  ,NFPRGPLX ,NFPNUMD
USE YOMSC2   , ONLY : NSLBR
USE YOMPHY1  , ONLY : TMERGL
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
USE YOMFPIOS , ONLY : NIOFPW   ,NBLIOFPW ,NIOBFFPW ,NPCKFFPW ,&
            &NEXPBFPW ,LIOFPW
USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,MILOS    ,&
            &MILONN   ,MILOSS   ,MWSTD    ,MWLSM   ,MWSTD4   ,MWLSM4   ,&
            &MWIC 
USE YOMWFPB  , ONLY : NLENWFPBL,WFPBUF   ,NSTAWFPB
USE YOMMP    , ONLY : NAFPB1   ,NFRSTLOFF,MYPROC
USE YEMGEO   , ONLY : EDELY

#ifdef DOC

!**** *SUWFPBUF*  - INITIALIZE BUFFER WFPBUF, WHICH CONTAINS THE WORKING FIELDS
!                   FOR HORIZONTAL INTERPOLATIONS : SIZE OF THE BOX, INDEXES
!                   AND WEIGHTS

!     PURPOSE.
!     --------
!        READ OR COMPUTE INPUT/OUTPUT LAND-SEA MASK, COMPUTE WEIGHTS AND INDEX,
!        THEN FILL BUFFER
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.

!**   INTERFACE.
!     ----------
!       *CALL* *SUWFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!     INPUT:
!      KLA      : Latitude index of the point numbered 1
!                 (DM-local).
!      KLON     : Longitude index of the point numbered 7
!                 (DM-local).
!      KLONN    : Longitude index of the point numbered 13
!                 (DM-local).
!      KLOS     : Longitude index of the point numbered 9
!                 (DM-local).
!      KLOSS    : Longitude index of the point numbered 15
!                 (DM-local).
!      PDLAT    : Meridian linear weight.
!                 (DM-local).
!      PDLO     : Zonal linear weight for the latitude of the point numbered 5.
!                 (DM-local).
!      PDLO1    : Zonal linear weight for the latitude of the point numbered 1.
!                 (DM-local).
!      PDLO2    : Zonal linear weight for the latitude of the point numbered 3.
!                 (DM-local).
!      PDLO3    : Zonal linear weight for the latitude of the point numbered 11.
!                 (DM-local).

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls:
!       - CPCLIMI,CPCLIMO,RDCLIMO,RDECCLIMO,SUHOW2,SUHOWLSM,SC2WRG
!       - the DM processor communication routine FPDISPTOPROC1
!       - some MIO routines

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        g. radnoti 95-01-30: call suehow in ALADIN case
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        Modified by K. YESSAD (MARCH 1997):
!          - optimisations.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        C.Fischer: 97-10-23 Plug in SUEHOW2, SUEHOWLSM for Aladin
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE/LLPOLE in 'CALL SUHOW2/SUHOWLSM'.
!        G. Radnoti: 98-09-09 new calling sequence for rdclimo
!        R. El Khatib : 98-10-07 Simplified scanning & substantial rewrite
!        D. Giard : 99-07-26 argument KBINL suppressed 
!        R. El Khatib : 99-03-18 NFPSIZEL replaced by NFPNUMD
!        J.Boutahar : 2000-03-01 new treatment of the Lakes in Fullpos
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KLA(NFPRGPL)
INTEGER_M,INTENT(IN) :: KLON(NFPRGPL)
INTEGER_M,INTENT(IN) :: KLONN(NFPRGPL)
INTEGER_M,INTENT(IN) :: KLOS(NFPRGPL)
INTEGER_M,INTENT(IN) :: KLOSS(NFPRGPL)
REAL_B,INTENT(IN) :: PDLAT(NFPRGPL)
REAL_B,INTENT(IN) :: PDLO (NFPRGPL)
REAL_B,INTENT(IN) :: PDLO1(NFPRGPL)
REAL_B,INTENT(IN) :: PDLO2(NFPRGPL)
REAL_B,INTENT(IN) :: PDLO3(NFPRGPL)

!     LOCAL:
INTEGER_M :: ICLAC(NFPRGPL)
REAL_B :: ZWORK(MAX(1,NFPRGPL),NWFPOS)
REAL_B :: ZFP(NFPROMAL,NWFPOS)
REAL_B :: ZDUM(1)
CHARACTER*16 CLNAME(1)

INTEGER_M,ALLOCATABLE :: IL0(:,:)
REAL_B,ALLOCATABLE :: ZITMIN(:), ZTSIN(:)
REAL_B,ALLOCATABLE :: ZITMOUT(:), ZITMOUTG(:), ZTSOUT(:)

LOGICAL LLMASK(1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAFPB, IEND, IFPCT, ILENBUF, ILSIM, IMESSP,&
             &IPARAM, IPKTBUF, IREADS, IST, JBSR, JFLD, &
             &JFP, JSLBR, JDOM, IBINL, IWSTD, IWLSM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEZON


INTERFACE
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS AND ALLOCATIONS.
!           --------------------------------------------

IF (LMESSP) THEN
  IMESSP=1
  IAFPB=NAFPB1
ELSE
  IMESSP=0
  IAFPB=NPROMA
ENDIF
IPKTBUF=NSLBR-NDGSAL+1
ILENBUF=IAFPB*IPKTBUF

!     ------------------------------------------------------------------

!*       5. COMPUTE STANDART WEIGHTS AND INDEXES
!           ------------------------------------

!*       1. QUADRATIC (12 POINTS) INTERPOLATIONS

IF (MWSTD > 0) THEN

  IBINL=0
  IWSTD=MWSTD
  IF (LELAM) THEN
    CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     &IBINL,NFPRGPL,KLA,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZWORK(1,IWSTD))
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,RLATIG(NDGSAFPH+NFRSTLOFF),&
     &IBINL,NFPRGPL,KLA,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,IWSTD))
  ENDIF

ENDIF

!*       2. BILINEAR (4 POINTS) INTERPOLATIONS

IF (MWSTD4 > 0) THEN

  IBINL=1
  IWSTD=MWSTD4
  IF (LELAM) THEN
    CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     &IBINL,NFPRGPL,KLA,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZWORK(1,IWSTD))
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,RLATIG(NDGSAFPH+NFRSTLOFF),&
     &IBINL,NFPRGPL,KLA,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,IWSTD))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6. COMPUTE LAND/SEA MASK-DEPENDANT WEIGHTS
!           ---------------------------------------

IF (MWLSM > 0 .OR. MWLSM4 > 0) THEN

!       Quadratic versus bilinear interpolations
  IF (MWLSM4 > 0) THEN
    IBINL=1
    IWLSM=MWLSM4
  ELSE
    IBINL=0
    IWLSM=MWLSM
  ENDIF

!       NB : IL0 should be computed somewhere here once.
  ALLOCATE(IL0(NFPRGPL,0:3))

!*       1. READ INPUT LAND-SEA MASK, FILL INTERPOLATION BUFFER
!           (remark : interpolation buffer is REALLY needed only if NFPCLI=0)

  ALLOCATE(ZITMIN(ILENBUF))
  CALL CPCLIMI(IMESSP,KLA,KLON,KLONN,KLOS,KLOSS,&
   &ZITMIN,IL0,NFPRGPL,1,CNLSM)

!*       2. READ INPUT SURFACE TEMPERATURE, FILL INTERPOLATION BUFFER
!           (remark : interpolation buffer is REALLY needed only if NFPCLI=0)

  ALLOCATE(ZTSIN(ILENBUF))
  CALL CPCLIMI(IMESSP,KLA,KLON,KLONN,KLOS,KLOSS,&
   &ZTSIN,IL0,NFPRGPL,1,CNST)


!*       3. Compute output land-sea mask

  ALLOCATE(ZITMOUT(NFPRGPLX))

  IF (NFPCLI == 0) THEN

!         Interpolate land-sea mask
    CALL CPCLIMO(IBINL,KLA,KLON,KLONN,KLOS,KLOSS,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZITMOUT,NFPRGPL)

  ELSE

!         read land-sea mask from output climatology :
    IPARAM=172
    ALLOCATE(ZITMOUTG(NFPRGPG))

!         Processor #1 reads from file and send to all processors
    IF (MYPROC == 1) THEN
      LLMASK(:)=.FALSE.
      IF (.NOT.LARPEGEF) THEN
        CALL RDECCLIMO(ZITMOUTG,NFPRGPG,1,CNLSM,NFPCLI,LLMASK)
      ELSE
        LLEZON=.FALSE.
        CLNAME(1)=CNLSM
        CALL RDCLIMO(LLEZON,ZDUM,1,ZITMOUTG,NFPRGPG,1,CLNAME,NFPCLI,LLMASK)
      ENDIF
      IF(NPROC > 1)THEN
        CALL ISNDGPFFP(ZITMOUTG,ZITMOUT,IPARAM,0)
      ELSE
        ZITMOUT(1:NFPRGPL)=ZITMOUTG(1:NFPRGPL)
      ENDIF
    ENDIF

!         All processors recieve local array from processor #1
    IF(NPROC > 1)THEN
      CALL IRCVGPFFP(ZITMOUT,ZITMOUTG,IPARAM,0,1)
    ENDIF

    DEALLOCATE(ZITMOUTG)

  ENDIF

!*       4. Compute output surface temperature

  ALLOCATE(ZTSOUT(NFPRGPL))
  DO JFP=1,NFPRGPL
    ZTSOUT(JFP)=-999._JPRB
  ENDDO

!*       5. Compute resulting weights

  ILSIM=1

  IF (LELAM) THEN
    CALL SUEHOWLSM(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     &IAFPB,IPKTBUF,&
     &TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,&
     &ILSIM,IBINL,NFPRGPL,KLA,IL0,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,&
     &ICLAC,ZWORK(1,IWLSM))
  ELSE
    CALL SUHOWLSM(NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     &RLATIG(NDGSAFPH+NFRSTLOFF),IAFPB,IPKTBUF,&
     &TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,&
     &ILSIM,IBINL,NFPRGPL,KLA,IL0,&
     &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,&
     &ICLAC,ZWORK(1,IWLSM))
  ENDIF

!*       6. Deallocations

  DEALLOCATE(ZITMIN)
  DEALLOCATE(ZTSIN)
  DEALLOCATE(ZITMOUT)
  DEALLOCATE(ZTSOUT)
  DEALLOCATE(IL0)

ENDIF

!     ------------------------------------------------------------------

!*       7. INITIALIZE BUFFER/WORKFILE VIA AN INTERMEDIATE MEMORY
!           TRANSFER IN ARRAY ZWORK.
!           -----------------------------------------------------

!*       7.2 FILL ZWORK.

IF (MILA > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MILA)=REAL(KLA(JFP),JPRB)
  ENDDO
ENDIF

IF (MILON > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MILON)=REAL(KLON(JFP),JPRB)
  ENDDO
ENDIF

IF (MILOS > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MILOS)=REAL(KLOS(JFP),JPRB)
  ENDDO
ENDIF

IF (MILONN > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MILONN)=REAL(KLONN(JFP),JPRB)
  ENDDO
ENDIF

IF (MILOSS > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MILOSS)=REAL(KLOSS(JFP),JPRB)
  ENDDO
ENDIF

IF (MBOX > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MBOX)=REAL(NFPNUMD(JFP),JPRB)
  ENDDO
ENDIF

IF (MWIC > 0) THEN
  DO JFP=1,NFPRGPL
    ZWORK(JFP,MWIC)=REAL(ICLAC(JFP),JPRB)
  ENDDO
ENDIF
!*       7.3 INFORMATION ON WORKFILE IF IO SCHEME.

IF(LIOFPW) THEN
  IREADS=0
  CALL MIOBUFR(NIOFPW,NIOBFFPW,ZDUM,ZDUM,NBLIOFPW)
  CALL MIOSREC(NIOFPW,IREADS,0,NFPTBSRL,0,0)
ENDIF

!*       7.4 ALLOCATE BUFFER

ALLOCATE(WFPBUF(NLENWFPBL))
WRITE(NULOUT,9990) 'WFPBUF   ',SIZE(WFPBUF   ),SHAPE(WFPBUF   )

!*       7.5 FILL BUFFER AND WRITE RECORD

DO JSLBR=NDGSAL,NSLBR
  DO JBSR=1,NFPBSR(JSLBR)

    IFPCT=NFPSTAP(JSLBR)+JBSR
    IST =NFPINT(IFPCT,1)
    IEND=NFPINT(IFPCT,2)

    DO JFLD=1,NWFPOS
      DO JFP=IST,IEND
        ZFP(JFP,JFLD)=ZWORK(NFPSORT(JFP,IFPCT),JFLD)
      ENDDO
      DO JFP=IEND+1,NFPROMAL
        ZFP(JFP,JFLD)=_ZERO_
      ENDDO
    ENDDO

    CALL SC2WRG(NFPROMAL,IFPCT,NWFPOS,NIOFPW,1,WFPBUF,NLENWFPBL,&
     &NSTAWFPB(IFPCT),1,LIOFPW,IST,IEND,NPCKFFPW,NEXPBFPW,ZFP)

  ENDDO
ENDDO


! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUWFPBUF
