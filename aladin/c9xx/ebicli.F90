!option! -O nomove
SUBROUTINE EBICLI(YDGEOMETRY,KFLD,KNIV,CDPREF,CDSUFF,KNUM,PFLD,LDBIP,LDWRI,LDPAC)

!**** *EBICLI * - Biperiodicization of climate fields

!     Purpose.
!     --------
!       Biperiodicization and correction of climate fields and writing to fa

!**   Interface. 
!     ----------
!       CALL EBICLI(...)

!     Explicit arguments :
!     --------------------
!       KFLD   : Number of fields
!       KNIV   : Vertical level index
!       CDPREF : Prefix of *FA* name
!       CDSUFF : Suffix of *FA* name
!       KNUM   : Logical unit number of *FA* file
!       PFLD   : Fields array
!       LDBIP  : .TRUE. if the field should be biperiodicized
!       LDWRI  : .TRUE. if the field should be written out to *FA* file
!       LDPAC  : .TRUE. if the field should be packed

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!      T. Szabo
!      Original : 98-10-29

!     Modifications.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Rewrite
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-08-03 implicit size for input char arrays (fix)
!      O.Spaniel     Oct-2004 cleaning AL29
!      S.Ivatek-Sahdan : 04-11-30 pre29 dbg index in loop
!      D. Giard : 05-04-07 Packing or not 
!   P.Marguinaud : 28-05-2010 Change SUMPIOH interface
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 27-Sep-2013 Support for flexible location of biperiodicization
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 08-Dec-2015 new interface to extfpf
!      R. El Khatib 18-Avr-2016 fix a potential bounds violation with RFPBUF
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC
USE PARFPOS  , ONLY : JPOSPHY 
USE YOMFPC   , ONLY : NFPCLI   ,NFPLAKE  ,NFPDOM   ,WSXI     ,WDXI     ,&
 & WSXO     ,WDXO     ,LTRACEFP ,NFPCAPE  ,CFPPHY   ,NFPPHY   ,&
 & CFPXFU   ,NFPXFU   ,CFP2DF   ,NFP2DF   ,NFP3H    ,NFP3S    ,&
 & CFPFMT   ,NFP3F 
USE YOMFPD   , ONLY : NFPSIZEG ,NLAT     ,NLON     ,NFPLUX   ,NFPGUX
USE YOMFPG   , ONLY : NFPRGPL  ,NFPRGPG_DEP,NFPRGPLX ,NFPRGPG ,LFPOSBUF ,&
 & LFPOSHOR, LFPEZO  
USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOM4FPOS , ONLY : NFPOSPHY
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT
USE PTRFPB2  , ONLY : NFPVT0   ,MFPVT0
USE YOMRFPB  , ONLY : RFPBUF
USE YOMRFPDS , ONLY : MOFPTR, NRFPOS
USE PTRFP4   , ONLY : YRQGFP
USE YOMDFPB  , ONLY : HFPBUF
USE YOMPFPB  , ONLY : GFPBUF
USE YOMAFN   , ONLY : GFP_SSW  ,GFP_DSW  ,GFP_PHYDS,GFP_PADOU,GFP_PADOV,&
 & GFP_FSU  ,GFP_ACOT ,GFP_DPAT ,GFP_SDOG   
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNIV(KFLD) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPREF(KFLD) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSUFF(KFLD) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLD(YDGEOMETRY%YRGEM%NGPTOTG,KFLD) 
LOGICAL           ,INTENT(IN)    :: LDBIP(KFLD) 
LOGICAL           ,INTENT(IN)    :: LDWRI(KFLD) 
LOGICAL           ,INTENT(IN)    :: LDPAC(KFLD) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JF, JI, JT, JLON, JGL, JBLOC
INTEGER(KIND=JPIM) :: IFLD, IST, IEND, IOFF, IOFF0
INTEGER(KIND=JPIM) :: IREP, IERR, IA, ID
INTEGER(KIND=JPIM) :: ISDO, IOFFE
INTEGER(KIND=JPIM) :: IGRIBC, IGRIBO, IBPDG, IBCSP, ITRON, ILAP, IMOD
INTEGER(KIND=JPIM) :: ILOC(KFLD),ICODS(KFLD), INFD(NPROC), IFLDOFF(NPROC)
INTEGER(KIND=JPIM) :: ILOCX(JPOSPHY), IFPTR(JPOSPHY), ICODM(KFLD)
INTEGER(KIND=JPIM) :: IESIZE

REAL(KIND=JPRB) :: ZMAX, ZMIN, ZAVE, ZRSIZE, ZEMIN, ZEMAX, ZRCSIZE, ZEAVE, ZRESIZE
REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:,:), ZGFP(:,:), ZA(:), ZD(:), ZTMP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZU(:), ZV(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSDO(:), ZCI(:), ZE(:)

CHARACTER(LEN=16) :: CLNAME
CHARACTER(LEN=1)  :: CLCONF

LOGICAL :: LLCONV, LLU, LLV, LLBOYD, LLRAW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cvlaniso.intfb.h"
#include "extfpf.intfb.h"
#include "fpezo2h.intfb.h"
#include "sufpsc2.intfb.h"
#include "sufptr2.intfb.h"
#include "sumpioh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBICLI',0,ZHOOK_HANDLE)

ASSOCIATE(NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NGPTOTG=>YDGEOMETRY%YRGEM%NGPTOTG)
!     ------------------------------------------------------------------

!      1. Biperiodicization
!         -----------------

IF ((NDGLG > NDGUXG .OR. NDLON > NDLUXG) .AND. ANY(LDBIP)) THEN

!      1.1 Mini-setup for fullpos 

!      1.1.1 "User-control" variables

  NFPCLI   = 0
  NFPLAKE  = 0
  NFPDOM   = 1
  NFPCAPE  = 1
  LTRACEFP = .TRUE.
  CFPFMT   = 'LELAM'

  NLAT     = NDGLG
  NLON     = NDLON
  NFPLUX   = NDLUXG
  NFPGUX   = NDGUXG

  NFPXFLD  = -999

  LLBOYD   = .FALSE.
  LLRAW    = .FALSE.

!      1.1.2 Internal variables

! Control

  NFPRGPG  = NLON(1)*NLAT(1)
  NFPRGPG_DEP = NFPRGPG
  LFPOSBUF =.TRUE.
  LFPOSHOR =.TRUE.
  LFPEZO   =.TRUE.

  SELECT CASE (NPROC)

  CASE (1)

!     Distribution

    NFPRGPL  = NFPRGPG
    NFPRGPLX = NFPRGPG
    NFPSIZEG(1)=NFPRGPG
    ALLOCATE(NFPRGPNUM(1))
    NFPRGPNUM(1)=NFPRGPL
    ALLOCATE(NFPRGPIND(NFPRGPL,1))
    DO JI=1,NFPRGPL
      NFPRGPIND(JI,1)=JI
    ENDDO

!     Intra-node segmentation

    CALL SUFPSC2(YDGEOMETRY%YRDIM)

  CASE DEFAULT

    CALL ABOR1('EBICLI : NOT READY FOR NPROC /= 1 !')

  END SELECT

! Input fields interface

  IFPTR(:)=0
  ICODM(:)=0
  IERR=0
  DO JF=1,KFLD
    CLNAME=TRIM(CDPREF(JF))//CDSUFF(JF) ! Should be enough
    DO JT=1,JPOSPHY
      IF (GFP_PHYDS(JT)%CLNAME == CLNAME) THEN
        IFPTR(JT)=JF
        ICODM(JF)=JT
        EXIT
      ENDIF
    ENDDO
    IF (ICODM(JF) == 0) THEN
      IERR=IERR+1
!     Temporary fix 1 : let it free
      WRITE(NULOUT,*) 'FULLPOS : UNKNOWN FIELD ''',CLNAME,'''',&
       & ' => TREATED AS GFP_FSU(',IERR,')'  
      IFPTR(GFP_FSU(IERR)%ICOD)=JF
      ICODM(JF)=GFP_FSU(IERR)%ICOD
!     End Temporary fix 1
    ENDIF
  ENDDO
!     Temporary fix 2
!  IF (IERR /= 0) CALL ABOR1('EBICLI : UNKNOWN FIELDS')
!     End Temporary fix 2

!      1.2 Fullpos biperiodicization

! 2nd setup

  CFPXFU(:) = ' '
  CFP2DF(:) = ' '
  NFPXFU    = 0
  NFP2DF    = 0
  NFP3H     = 0
  NFP3S     = 0
  NFP3F     = 0
  IFLD= 0
  ICODS(:)= 0
  DO JF=1,KFLD
    IF (LDBIP(JF)) THEN
      IFLD=IFLD+1
      CFPPHY(IFLD)=GFP_PHYDS(ICODM(JF))%CLNAME
      ICODS(IFLD)=ICODM(JF)
      ILOC(IFLD)=JF
    ENDIF
    IF (ICODM(JF) == GFP_SSW%ICOD) THEN
      WSXI=MAXVAL(PFLD(:,JF))
      WRITE(NULOUT,*) 'WSXI = ',WSXI
      WSXO=WSXI
    ELSEIF(ICODM(JF) == GFP_DSW%ICOD) THEN
      WDXI=MAXVAL(PFLD(:,JF))
      WRITE(NULOUT,*) 'WDXI = ',WDXI
      WDXO=WDXI
    ENDIF
  ENDDO
  NFPPHY=IFLD
  NFPOSPHY=NFPPHY
  CALL SUFPTR2
  ILOCX(:)=0
  DO JT=1,NFPVT0
    DO JF=1,KFLD
      IF (ICODM(JF) == MFPVT0(JT)) THEN
        ILOCX(JT)=JF
        EXIT
      ENDIF
    ENDDO
  ENDDO
  MOFPTR(:)=0
  NRFPOS=0
! Dummy allocation of background climatology used in fullpos:
  ALLOCATE(RFPBUF(NFPROMA,0:NRFPOS,NFPBLOCS))


  DO JF=1,KFLD
    IF (ICODM(JF) == GFP_ACOT%ICOD .OR. ICODM(JF) == GFP_DPAT%ICOD) THEN
      IA=IFPTR(GFP_ACOT%ICOD)
      ID=IFPTR(GFP_DPAT%ICOD)
      ISDO=IFPTR(GFP_SDOG%ICOD)
      IF (IA <= 0 .OR. ID <= 0 .OR. ISDO <= 0) THEN
        CALL ABOR1('EBICLI : ERROR IA/ID/ISDO')
      ENDIF
      ALLOCATE(ZA(NFPRGPG))
      ZA(:)=0._JPRB
      ALLOCATE(ZD(NFPRGPG))
      ZD(:)=0._JPRB
      ALLOCATE(ZSDO(NFPRGPG))
      ZSDO(:)=0._JPRB
      ALLOCATE(ZU(NFPRGPG))
      ALLOCATE(ZV(NFPRGPG))
      IOFF0=0
      IOFF =0
      DO JGL=1,NDGUXG
        DO JLON=1,NDLUXG
          ZA(IOFF0+JLON)=PFLD(IOFF+JLON,IA)
          ZD(IOFF0+JLON)=PFLD(IOFF+JLON,ID)
          ZSDO(IOFF0+JLON)=PFLD(IOFF+JLON,ISDO)
        ENDDO
        IOFF0=IOFF0+NDLON
        IOFF =IOFF +NDLUXG
      ENDDO
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.TRUE.
      CALL CVLANISO(1,NFPRGPG,NFPRGPG,LLCONV,LLU,LLV,ZA,ZD,ZU,ZV,ZSDO)  
      DEALLOCATE(ZA)
      DEALLOCATE(ZD)
      DEALLOCATE(ZSDO)
      EXIT
    ENDIF
  ENDDO

! Treatment of auxilary fields

  IF (NFPVT0 > 0) THEN
    NFPBFOUT=NFPVT0
    CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,NFPBFOUT)
    DO JF=1,NFPBFOUT
      YRQGFP%ICOD(JF)=MFPVT0(JF)
    ENDDO
    ALLOCATE(GFPBUF(NFPROMA,NFPVT0,NFPBLOCS))
    ALLOCATE(ZREAL(NFPRGPG,NFPBFOUT))
    DO JF=1,NFPBFOUT
      IF (ILOCX(JF) /= 0) THEN
        IOFF0=0
        IOFF =0
        DO JGL=1,NDGUXG
          DO JLON=1,NDLUXG
            ZREAL(IOFF0+JLON,JF)=PFLD(IOFF+JLON,ILOCX(JF))
          ENDDO
          IOFF0=IOFF0+NDLON
          IOFF =IOFF +NDLUXG
        ENDDO
      ELSEIF (YRQGFP%ICOD(JF) == GFP_PADOU%ICOD) THEN
        DO JI=1,NFPRGPG
          ZREAL(JI,JF)=ZU(JI)
        ENDDO 
      ELSEIF (YRQGFP%ICOD(JF) == GFP_PADOV%ICOD) THEN
        DO JI=1,NFPRGPG
          ZREAL(JI,JF)=ZV(JI)
        ENDDO
      ELSE
        CALL ABOR1('EBICLI : MISSING INPUT FIELD')
      ENDIF
    ENDDO
    ALLOCATE(ZGFP(NFPROMA,NFPBFOUT))
    DO JBLOC=1,NFPBLOCS
      IST =NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      DO JF=1,NFPBFOUT
        DO JI=IST,IEND
          GFPBUF(JI,JF,JBLOC)=ZREAL(NFPSORT(JI,JBLOC),JF)
        ENDDO
      ENDDO
    ENDDO
    DEALLOCATE(ZGFP)
    DEALLOCATE(ZREAL)
    CLCONF='G'   
    CALL FPEZO2H(YDGEOMETRY%YRSTA,LLBOYD,LLRAW,CLCONF,GFPBUF)
  ENDIF

! Treatment of actual fields

  IF (NFPOSPHY > 0) THEN
    NFPBFOUT=NFPOSPHY
    CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,NFPBFOUT)
    DO JF=1,NFPBFOUT
      YRQGFP%ICOD(JF)=ICODS(JF)
    ENDDO
    ALLOCATE(HFPBUF(NFPROMA,NFPBFOUT,NFPBLOCS))
    ALLOCATE(ZREAL(NFPRGPG,NFPBFOUT))
    DO JF=1,NFPBFOUT
      IF (ILOC(JF) /= 0) THEN
        IOFF0=0
        IOFF =0
        DO JGL=1,NDGUXG
          DO JLON=1,NDLUXG
            ZREAL(IOFF0+JLON,JF)=PFLD(IOFF+JLON,ILOC(JF))
          ENDDO
          IOFF0=IOFF0+NDLON
          IOFF =IOFF +NDLUXG
        ENDDO
      ELSEIF (YRQGFP%ICOD(JF) == GFP_PADOU%ICOD) THEN
        DO JI=1,NFPRGPG
          ZREAL(JI,JF)=ZU(JI)
        ENDDO
      ELSEIF (YRQGFP%ICOD(JF) == GFP_PADOV%ICOD) THEN
        DO JI=1,NFPRGPG
          ZREAL(JI,JF)=ZV(JI)
        ENDDO
      ELSE
        CALL ABOR1('EBICLI : MISSING INPUT FIELD')
      ENDIF
    ENDDO
    ALLOCATE(ZGFP(NFPROMA,NFPBFOUT))
    DO JBLOC=1,NFPBLOCS
      IST =NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      DO JF=1,NFPBFOUT
        DO JI=IST,IEND
          HFPBUF(JI,JF,JBLOC)=ZREAL(NFPSORT(JI,JBLOC),JF)
        ENDDO
      ENDDO
    ENDDO
    DEALLOCATE(ZGFP)
    DEALLOCATE(ZREAL)
    CLCONF='P'
    CALL FPEZO2H(YDGEOMETRY%YRSTA,LLBOYD,LLRAW,CLCONF,HFPBUF)

!   Get out biperiodicized fields
    IST=1
    CALL SUMPIOH(NPROC,NPROC,NFPBFOUT,INFD,IFLDOFF)
    ALLOCATE(ZREAL(NGPTOTG,NFPBFOUT))
    CALL EXTFPF(NFPBFOUT,INFD,IFLDOFF,IST,NFPROMA,NFPBFOUT,NFPBLOCS,NFPEND, &
     & NFPRGPG,NFPRGPNUM,NFPRGPIND,HFPBUF,ZREAL)

    ALLOCATE(ZTMP(NGPTOTG))

    DO JF=1,NFPBFOUT
      DO JI=1,NGPTOTG
        ZTMP(JI)=PFLD(JI,ILOC(JF))
        PFLD(JI,ILOC(JF))=ZREAL(JI,JF)
      ENDDO
!    Restore C+I values
      IOFF0=0
      IOFF =0
      DO JGL=1,NDGUXG
        DO JLON=1,NDLUXG
          PFLD(IOFF+JLON,ILOC(JF))=ZTMP(IOFF0+JLON)
        ENDDO
        IOFF0=IOFF0+NDLUXG
        IOFF=IOFF+NDLON
      ENDDO
    ENDDO
    DEALLOCATE(ZREAL)
    DEALLOCATE(ZTMP)

  ENDIF

! Deallocations

  DEALLOCATE(NFPRGPNUM)
  DEALLOCATE(NFPRGPIND)
  DEALLOCATE(NFPSTART)
  DEALLOCATE(NFPEND)
  DEALLOCATE(NFPSORT)
  DEALLOCATE(MFPVT0)
  DEALLOCATE(RFPBUF)
  IF (NFPVT0 > 0) THEN
    DEALLOCATE(GFPBUF)
  ENDIF
  IF (NFPOSPHY > 0) THEN
    DEALLOCATE(HFPBUF)
  ENDIF
  IF (ALLOCATED(ZU)) DEALLOCATE(ZU)
  IF (ALLOCATED(ZV)) DEALLOCATE(ZV)
ENDIF

!      2. Diagnostics
!         -----------

ZRSIZE=1.0_JPRB/REAL(NGPTOTG,JPRB)

!      2.1 Not biperiodicized fields

IF (.NOT.ALL(LDBIP)) THEN
  WRITE(NULOUT,'(1X,A16,'' : '',3(9X,A3,10X))')&
   & '  EBICLI NORMS  ', 'MAX','AVE','MIN'  
  DO JF=1,KFLD
    IF (LDBIP(JF)) CYCLE
    CLNAME=TRIM(CDPREF(JF))//CDSUFF(JF)
    ZMAX=MAXVAL(PFLD(:,JF))
    ZMIN=MINVAL(PFLD(:,JF))
    ZAVE=SUM(PFLD(:,JF))*ZRSIZE
    WRITE(NULOUT,'(1X,A16,'' : '',3(E21.15,1X))') CLNAME,ZMAX,ZAVE,ZMIN
  ENDDO
ENDIF

!      2.2 Biperiodicized fields

IF (ANY(LDBIP)) THEN
  WRITE(NULOUT,'(1X,A16,'' : '',3(7X,A7,8X),3(8X,A5,9X))')&
   & '  EBICLI NORMS  ','C+I/MAX','C+I/AVE','C+I/MIN','E/MAX','E/AVE','E/MIN'
  ZRCSIZE=1.0_JPRB/REAL(NFPLUX*NFPGUX,JPRB)
  ALLOCATE(ZCI(NFPLUX*NFPGUX))
  IESIZE=NLON(1)*NLAT(1)-NFPLUX*NFPGUX
  ALLOCATE(ZE(IESIZE))
  DO JF=1,KFLD
    IF (.NOT.LDBIP(JF)) CYCLE
    CLNAME=TRIM(CDPREF(JF))//CDSUFF(JF)
    IOFF=0
    IOFF0=0
    IOFFE=0 
    DO JGL=1,NDGUXG
      DO JLON=1,NDLUXG
        ZCI(IOFF0+JLON)=PFLD(IOFF+JLON,JF)
      ENDDO
      IOFF0=IOFF0+NDLUXG
      DO JLON=NDLUXG+1,NDLON
        ZE(IOFFE+JLON-NDLUXG)=PFLD(IOFF+JLON,JF)
      ENDDO
      IOFFE=IOFFE+NDLON-NDLUXG
      IOFF=IOFF+NDLON
    ENDDO
    DO JGL=NDGUXG+1,NDGLG
      DO JLON=1,NDLON
        ZE(IOFFE+JLON)=PFLD(IOFF+JLON,JF)
      ENDDO
      IOFFE=IOFFE+NDLON
      IOFF=IOFF+NDLON
    ENDDO
    ZMAX=MAXVAL(ZCI)
    ZMIN=MINVAL(ZCI)
    ZAVE=SUM(ZCI)*ZRCSIZE
    IF (IESIZE /= 0_JPIM) THEN
      ZEMAX=MAXVAL(ZE)
      ZEMIN=MINVAL(ZE)
      ZRESIZE=1.0_JPRB/REAL(IESIZE,JPRB)
      ZEAVE=SUM(ZE)*ZRESIZE
      WRITE(NULOUT,'(1X,A16,'' : '',6(E21.15,1X))') CLNAME,ZMAX,ZAVE,ZMIN,&
       & ZEMAX,ZEAVE,ZEMIN
    ELSE
      WRITE(NULOUT,'(1X,A16,'' : '',3(E21.15,1X))') CLNAME,ZMAX,ZAVE,ZMIN
    ENDIF
  ENDDO
  DEALLOCATE(ZCI)
  DEALLOCATE(ZE)
ENDIF

!      3. Output
!         ------

DO JF=1,KFLD
  IF (LDWRI(JF)) THEN
! Get GRIB options
    IGRIBC=0
    IGRIBO=0
    IBPDG=0
    IBCSP=0
    ITRON=0
    ILAP=0
    IMOD=0
    CALL FAVEUR(IREP,KNUM,IGRIBC,IBPDG,IBCSP,ITRON,ILAP,IMOD)
    IF (IGRIBC == -1 .OR. IGRIBC == 3) THEN
      IGRIBO=-1
    ELSE
      IGRIBO=0
    ENDIF

    IF (.NOT.LDPAC(JF)) THEN
!   Change GRIB level of coding to "none"
      CALL FAGOTE(IREP,KNUM,IGRIBO,IBPDG,IBCSP,ITRON,ILAP,IMOD)
    ENDIF
    CALL FAIENC(IREP,KNUM,CDPREF(JF),KNIV(JF),CDSUFF(JF),PFLD(1,JF),.FALSE.)
! Reset previous GRIB options
    IF (.NOT.LDPAC(JF)) THEN
      CALL FAGOTE(IREP,KNUM,IGRIBC,IBPDG,IBCSP,ITRON,ILAP,IMOD)
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EBICLI',1,ZHOOK_HANDLE)
END SUBROUTINE EBICLI
