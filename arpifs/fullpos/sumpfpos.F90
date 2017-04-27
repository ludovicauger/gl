SUBROUTINE SUMPFPOS(YDFPUSERGEO,LDFPBUF,PLA,PLO,PGM,PNORX,PNORY,KNUMPROCFP_DEP,LDMASKG,KNUMPROCFP)

!**** *SUMPFPOS*  - SET UP MESSAGE PASSINF FOR FULL-POS

!     PURPOSE.
!     --------
!        To initialize control array for the distribution and 
!        to distribute some global fields (DM distribution linked
!        to arrival geometry).

!        Computes the following variables:
!        RFPLA,RFPLO,RFPGM,RFPNORX,RFPNORY,LFPMASKL
!        NFPRGPL,NFPRGPLX
!        NFPRGPNUM,NFPRGPIND
!        NUMPROCFP

!**   INTERFACE.
!     ----------
!       *CALL* *SUMPFPOS*

!        EXPLICIT ARGUMENTS
!        ------------------
!         INPUT : 
!         LDFPBUF      : .FALSE. if model and fullpos buffer have the same 
!                        characteristics
!         PLA, PLO, PGM: global latitudes, longitudes,map factor
!         PNORX, PNORY : global compass
!         KNUMPROCFP_DEP : MPI task number for each point on the interpolation grid
!         Output :
!         KNUMPROCFP     : MPI task number for each point on the output grid

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       SUPROCFP

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      Original : 98-10-05 from sufpg

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad: 27-Feb-2007 Move old code in SUMPFPOS_DEP, adapt to DM-arrival geometry.
!      R. El Khatib  24-Jul-2012 LFPDISTRIB replaced by NFPDISTRIB
!      R. El Khatib & Tayfun Dalkilic 13-Sep-2012 NFPDISTRIB=2
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2 (differentiation
!      between interpolation grid and output grid)
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 27-Jul-2016 bugfix for the case NFPBW* > 0 + recode LWIDER_DOM + optimize for Boyd
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMFPG   , ONLY : RFPLA, RFPLO, RFPGM, RFPNORX, NFPRGPL_DEP, RFPNORY, NFPRGPL, NFPRGPLX, NFPRGPG, &
 &                    NFPDISTRIB, NFPRGPG_DEP, LFPMASKL
USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND, NFPRGPIND_DEP, &
 &                    NFP2SEND, NFP2RECV, NFPSOURCE, NFPTARGET, NFP2SENDG, NFPSOURCEG
USE YOMMP0   , ONLY : MYPROC, NGPSET2PE, N_REGIONS_NS, N_REGIONS_EW, N_REGIONS, NPROC
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMFPC   , ONLY : LTRACEFP ,LALLOFP   ,NFPBOYD
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
LOGICAL           ,INTENT(IN)    :: LDFPBUF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLA(NFPRGPG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLO(NFPRGPG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NFPRGPG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORX(NFPRGPG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORY(NFPRGPG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMPROCFP_DEP(NFPRGPG_DEP)
LOGICAL           ,INTENT(IN)    :: LDMASKG(NFPRGPG)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNUMPROCFP(NFPRGPG)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPL, JJPG, IPLP(NPROC), JI, IROC, IGP, IBWXO, IBWYO
INTEGER(KIND=JPIM) :: IPROC_DEP, JA, JB, IGLOFF, IGL1, IGL2, IOFF, ILAST, IPROC
INTEGER(KIND=JPIM) :: ILOFF, JGL, JLON, IPOINT  ,IRESOL, ILOC, ILONF, ILATF, IND, IND1

LOGICAL :: LLETRANS

!     Arrays for data transposition :
INTEGER(KIND=JPIM) :: IPTRFRSTLAT(N_REGIONS_NS)
INTEGER(KIND=JPIM) :: IFRSTLAT(N_REGIONS_NS)
INTEGER(KIND=JPIM) :: ILSTLAT(N_REGIONS_NS)
INTEGER(KIND=JPIM) :: IONL(1:YDFPUSERGEO(1)%NLAT+N_REGIONS_NS-1,1:N_REGIONS_EW)
INTEGER(KIND=JPIM) :: ISTA(1:YDFPUSERGEO(1)%NLAT+N_REGIONS_NS-1,1:N_REGIONS_EW)
INTEGER(KIND=JPIM) :: IGPTOTL(N_REGIONS_NS,N_REGIONS_EW)
INTEGER(KIND=JPIM) :: IDEP(NFPRGPG), IARR(NFPRGPG_DEP)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "trans_inq.h"
#include "etrans_inq.h"

#include "abor1.intfb.h"

#include "updtrans.intfb.h"
#include "suprocfp.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMPFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(NLON=>YDFPUSERGEO%NLON, NLAT=>YDFPUSERGEO%NLAT, NFPLUX=>YDFPUSERGEO%NFPLUX, &
 & NFPGUX=>YDFPUSERGEO%NFPGUX, NFPBWX=>YDFPUSERGEO%NFPBWX, NFPBWY=>YDFPUSERGEO%NFPBWY, CFPGRID=>YDFPUSERGEO%CFPGRID)

!-----------------------------------------------------------------------

IF(LTRACEFP) WRITE(NULOUT,'('' SUMPFPOS PRINTS OUT : '')')

!*     1. COMPUTE CONTROL ARRAY FOR DISTRIBUTION
!         --------------------------------------

!     Number of output point each processor treats : 
ALLOCATE(NFPRGPNUM(NPROC))
IF (LALLOFP) THEN
  WRITE(NULOUT,9990) 'NFPRGPNUM',SIZE(NFPRGPNUM),SHAPE(NFPRGPNUM)
ENDIF

IF (NPROC == 1) THEN

  KNUMPROCFP(:)=1
  NFPRGPNUM(:)=NFPRGPG
  NFPRGPL=NFPRGPG
  NFPRGPLX=NFPRGPG
! Global index of each output point in each processor
  ALLOCATE(NFPRGPIND(NFPRGPG,NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990)'NFPRGPIND',SIZE(NFPRGPIND),SHAPE(NFPRGPIND)
  ENDIF
  DO JI=1,NFPRGPG
    NFPRGPIND(JI,:)=JI
  ENDDO

ELSEIF (NFPDISTRIB == 0) THEN

  KNUMPROCFP(:)=KNUMPROCFP_DEP(:)
  NFPRGPNUM=0
  DO JI=1,NFPRGPG
    NFPRGPNUM(KNUMPROCFP(JI))=NFPRGPNUM(KNUMPROCFP(JI))+1
  ENDDO
  NFPRGPL=NFPRGPNUM(MYPROC)
  NFPRGPLX=MAXVAL(NFPRGPNUM)
! Global index of each output point in each processor
  ALLOCATE(NFPRGPIND(NFPRGPLX,NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990)'NFPRGPIND',SIZE(NFPRGPIND),SHAPE(NFPRGPIND)
  ENDIF
  NFPRGPIND(:,:)=NFPRGPIND_DEP(:,:)

ELSEIF (NFPDISTRIB == 1) THEN

  CALL SUPROCFP(KNUMPROCFP)
  NFPRGPNUM=0
  DO JI=1,NFPRGPG
    NFPRGPNUM(KNUMPROCFP(JI))=NFPRGPNUM(KNUMPROCFP(JI))+1
  ENDDO
  NFPRGPL=NFPRGPNUM(MYPROC)
  NFPRGPLX=MAXVAL(NFPRGPNUM)
! Global index of each output point in each processor
  ALLOCATE(NFPRGPIND(NFPRGPLX,NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990)'NFPRGPIND',SIZE(NFPRGPIND),SHAPE(NFPRGPIND)
  ENDIF
  NFPRGPIND(:,:)=-9999999
  IPLP(:)=0
  DO JJPG=1,NFPRGPG
    IROC=KNUMPROCFP(JJPG)
    IPLP(IROC)=IPLP(IROC)+1
    NFPRGPIND(IPLP(IROC),IROC)=JJPG
  ENDDO

ELSEIF (NFPDISTRIB == 2) THEN

  IF (CFPGRID(1)=='LALON') CALL ABOR1 ('SUMPFPOS : NOT READY FOR LATLON DOMAIN IN TRANSPOSITION 2')
  IF (SIZE(NFPRESOL) > 1) CALL ABOR1 ('SUMPFPOS : NOT READY FOR MULTI-DOMAIN TRANSPOSITION 2')
  IRESOL=NFPRESOL(1)
  CALL UPDTRANS(IRESOL,LLETRANS)
  IF (LLETRANS) THEN
    CALL ETRANS_INQ(KRESOL=IRESOL,KPTRFRSTLAT=IPTRFRSTLAT,KLSTLAT=ILSTLAT, &
  &  KONL=IONL,KSTA=ISTA,KFRSTLAT=IFRSTLAT,KGPTOT=NFPRGPL,KGPTOTMX=NFPRGPLX,KGPTOTL=IGPTOTL)
  ELSE
    CALL TRANS_INQ(KRESOL=IRESOL,KPTRFRSTLAT=IPTRFRSTLAT,KLSTLAT=ILSTLAT, &
  &  KONL=IONL,KSTA=ISTA,KFRSTLAT=IFRSTLAT,KGPTOT=NFPRGPL,KGPTOTMX=NFPRGPLX,KGPTOTL=IGPTOTL)
  ENDIF

! Global index of each output point in each processor
  ALLOCATE(NFPRGPIND(NFPRGPLX,NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990)'NFPRGPIND',SIZE(NFPRGPIND),SHAPE(NFPRGPIND)
  ENDIF
  NFPRGPIND(:,:)=-9999999

! Double-loop on target tasks to determine the target distribution
  DO JA=1,N_REGIONS_NS
    IGLOFF=IPTRFRSTLAT(JA)
    IGL1 = IFRSTLAT(JA)
    IGL2 = ILSTLAT(JA)
    IOFF=0
    IF (JA > 1) THEN
      IF ( ILSTLAT(JA-1) == IFRSTLAT(JA) ) THEN
        ILAST=ILSTLAT(JA-1)-1
      ELSE
        ILAST=ILSTLAT(JA-1)
      ENDIF
      DO JI=IFRSTLAT(1),ILAST
        IOFF=IOFF+YDFPUSERGEO(1)%NFPRGRI(JI)
      ENDDO
    ENDIF
    DO JB=1,N_REGIONS(JA)
      IPROC=NGPSET2PE(JA,JB)
      ILOFF=0
      NFPRGPNUM(IPROC)=IGPTOTL(JA,JB)
      ILOC=0
      DO JGL=IGL1,IGL2
        DO JLON=1,IONL(IGLOFF+JGL-IGL1,JB)
!         IPOINT is the global adress of the local gridpoint in the task IPROC=(JA,JB)
          IPOINT=IOFF+ILOFF+ISTA(IGLOFF+JGL-IGL1,JB)+JLON-1
!         ILOC is the local address of the gridpoint in the task IPROC=(JA,JB)
          ILOC=ILOC+1
          NFPRGPIND(ILOC,IPROC)=IPOINT
          KNUMPROCFP(IPOINT)=IPROC
        ENDDO
        ILOFF=ILOFF+YDFPUSERGEO(1)%NFPRGRI(JGL)
      ENDDO
    ENDDO
  ENDDO

ELSE

  CALL ABOR1('SUMPFPOS : INTERNAL ERROR ON NFPDISTRIB')

ENDIF

!*     2. TRANSPOSITION
!         -------------

IF (NFPDISTRIB > 0) THEN

  ALLOCATE(NFP2SEND(NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990) 'NFP2SEND',SIZE(NFP2SEND),SHAPE(NFP2SEND)
  ENDIF
  ALLOCATE(NFP2RECV(NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990) 'NFP2RECV',SIZE(NFP2RECV),SHAPE(NFP2RECV)
  ENDIF

  IF (NFPBOYD /= 0) THEN
!   Global addresses of the interpolation gridpoints which are not in the output grid are set to zero :
    IARR(:)=0
    IDEP(:)=0
    IBWXO=NFPBWX(1)+(NLON(1)-NFPLUX(1))
    IBWYO=NFPBWY(1)+(NLAT(1)-NFPGUX(1))
    DO JLON=1+IBWXO,NLON(1)+IBWXO
      ILONF=MODULO(JLON-1-NFPBWX(1)-(NLON(1)-NFPLUX(1)),NLON(1))+1
      DO JGL=1+IBWYO,NLAT(1)+IBWYO
        ILATF=MODULO(JGL-1-NFPBWY(1)-(NLAT(1)-NFPGUX(1)),NLAT(1))+1
        IND1=(NFPLUX(1)+2*NFPBWX(1)+2*(NLON(1)-NFPLUX(1)))*(JGL-1)+JLON
        IND=NLON(1)*(ILATF-1)+ILONF
!       Global addresses of the output gridpoints in the interpolation grid
        IDEP(IND)=IND1
!       Global addresses of the interpolation gridpoints in the output grid 
        IARR(IND1)=IND
      ENDDO
    ENDDO
    ALLOCATE(NFP2SENDG(NFPRGPG_DEP))
    IF (LALLOFP) THEN
      WRITE(NULOUT,9990) 'NFP2SENDG',SIZE(NFP2SENDG),SHAPE(NFP2SENDG)
    ENDIF
  ELSE
    DO JI=1,NFPRGPG
      IDEP(JI)=JI
      IARR(JI)=JI
    ENDDO
  ENDIF

  NFP2SEND(:)=0
  DO JI=1,NFPRGPL_DEP
    IGP=IARR(NFPRGPIND_DEP(JI,MYPROC))
!   Skip gridpoints of the "Boyd window"
    IF (IGP > 0) THEN
      IPROC=KNUMPROCFP(IGP)
      NFP2SEND(IPROC)=NFP2SEND(IPROC)+1
    ENDIF
  ENDDO
! local indexes of the gridpoints in the source task to be distributed to the target distribution
  ALLOCATE(NFPSOURCE(MAXVAL(NFP2SEND(:)),NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990) 'NFPSOURCE',SIZE(NFPSOURCE),SHAPE(NFPSOURCE)
  ENDIF
  NFP2SEND(:)=0
  DO JI=1,NFPRGPL_DEP
    IGP=IARR(NFPRGPIND_DEP(JI,MYPROC))
!   Skip gridpoints of the "Boyd window"
    IF (IGP > 0) THEN
      IPROC=KNUMPROCFP(IGP)
      NFP2SEND(IPROC)=NFP2SEND(IPROC)+1
      NFPSOURCE(NFP2SEND(IPROC),IPROC)=JI
    ENDIF
  ENDDO

  NFP2RECV(:)=0
  DO JI=1,NFPRGPL
    IGP=IDEP(NFPRGPIND(JI,MYPROC))
    IF (IGP > 0) THEN
      IPROC_DEP=KNUMPROCFP_DEP(IGP)
      NFP2RECV(IPROC_DEP)=NFP2RECV(IPROC_DEP)+1
    ENDIF
  ENDDO
! Local indexes of the gridpoints in the target task to be received from the source distribution
  ALLOCATE(NFPTARGET(MAXVAL(NFP2RECV(:)),NPROC))
  IF (LALLOFP) THEN
    WRITE(NULOUT,9990) 'NFPTARGET',SIZE(NFPTARGET),SHAPE(NFPTARGET)
  ENDIF
  NFP2RECV(:)=0
  DO JI=1,NFPRGPL
    IGP=IDEP(NFPRGPIND(JI,MYPROC))
    IF (IGP > 0) THEN
      IPROC_DEP=KNUMPROCFP_DEP(IGP)
      NFP2RECV(IPROC_DEP)=NFP2RECV(IPROC_DEP)+1
      NFPTARGET(NFP2RECV(IPROC_DEP),IPROC_DEP)=JI
    ENDIF
  ENDDO

  IF (NFPBOYD /= 0) THEN

    NFP2SENDG(:)=0
    DO JI=1,NFPRGPG_DEP
      IGP=IARR(JI)
!     Skip gridpoints of the "Boyd window"
      IF (IGP > 0) THEN
        IPROC=KNUMPROCFP(IGP)
        NFP2SENDG(IPROC)=NFP2SENDG(IPROC)+1
      ENDIF
    ENDDO
!   local indexes of the gridpoints in the source task to be distributed to the target distribution
    ALLOCATE(NFPSOURCEG(MAXVAL(NFP2SENDG(:)),NPROC))
    IF (LALLOFP) THEN
      WRITE(NULOUT,9990) 'NFPSOURCEG',SIZE(NFPSOURCEG),SHAPE(NFPSOURCEG)
    ENDIF
    NFP2SENDG(:)=0
    DO JI=1,NFPRGPG_DEP
      IGP=IARR(JI)
!     Skip gridpoints of the "Boyd window"
      IF (IGP > 0) THEN
        IPROC=KNUMPROCFP(IGP)
        NFP2SENDG(IPROC)=NFP2SENDG(IPROC)+1
        NFPSOURCEG(NFP2SENDG(IPROC),IPROC)=JI
      ENDIF
    ENDDO
  ENDIF
ENDIF

!*     3. DISTRIBUTE FIELDS
!         -----------------

! ky: if lfpdistrib=f, this calculation will automatically ensure
!     that rfpla=rfpla_dep, rfplo=rfplo_dep.

IF (LDFPBUF) THEN
  ALLOCATE(RFPLA(NFPRGPL))
  ALLOCATE(RFPLO(NFPRGPL))
  ALLOCATE(RFPNORX(NFPRGPL))
  ALLOCATE(RFPNORY(NFPRGPL))
ENDIF
ALLOCATE(RFPGM(NFPRGPL))
ALLOCATE(LFPMASKL(NFPRGPL))
IF (LALLOFP) THEN
  IF (LDFPBUF) THEN
    WRITE(NULOUT,9990) 'RFPLA   ',SIZE(RFPLA),SHAPE(RFPLA)
    WRITE(NULOUT,9990) 'RFPLO   ',SIZE(RFPLO),SHAPE(RFPLO)
    WRITE(NULOUT,9990) 'RFPNORX ',SIZE(RFPNORX),SHAPE(RFPNORX)
    WRITE(NULOUT,9990) 'RFPNORY ',SIZE(RFPNORY),SHAPE(RFPNORY)
  ENDIF
  WRITE(NULOUT,9990) 'RFPGM   ',SIZE(RFPGM),SHAPE(RFPGM)
  WRITE(NULOUT,9990) 'LFPMASKL   ',SIZE(LFPMASKL),SHAPE(LFPMASKL)
ENDIF
IF (NFPRGPL > 0) THEN
  IF (NFPRGPL == NFPRGPG) THEN
    ! All points are treated by the same processor           
    IF (LDFPBUF) THEN
      RFPLA  (:)=PLA  (:)
      RFPLO  (:)=PLO  (:)
      RFPNORX(:)=PNORX(:)
      RFPNORY(:)=PNORY(:)
    ENDIF
    RFPGM  (:)=PGM  (:)
    LFPMASKL(:)=LDMASKG(:)
  ELSE
    ! Actual distribution
    IPL=0
    DO JJPG=1,NFPRGPG
      IF (KNUMPROCFP(JJPG) == MYPROC) THEN
        IPL=IPL+1
        IF (LDFPBUF) THEN
          RFPLA(IPL)=PLA(JJPG)
          RFPLO(IPL)=PLO(JJPG)
          RFPNORX(IPL)=PNORX(JJPG)
          RFPNORY(IPL)=PNORY(JJPG)
        ENDIF
        RFPGM(IPL)=PGM(JJPG)
        LFPMASKL(IPL)=LDMASKG(JJPG)
      ENDIF
    ENDDO
  ENDIF
ENDIF

!*     3. FINAL PRINTS OUT
!         ----------------

IF(LTRACEFP) WRITE(UNIT=NULOUT,FMT='('' NFPRGPL = '',I6,'' NFPRGPLX = '',I6)')&
 & NFPRGPL, NFPRGPLX  
CALL INI_IOSTREAM(KNUMPROCFP=KNUMPROCFP,KFPRGPL=NFPRGPL,KFPRGPG=NFPRGPG,KFPRGPLX=NFPRGPLX)
! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUMPFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SUMPFPOS
