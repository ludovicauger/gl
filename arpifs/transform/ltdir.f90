      SUBROUTINE LTDIR(CDCONF,KM,KMLOC,PSIA,PAIA,PSIATC,PAIATC,
     &                 PLEPO,PLEPOTC,PEPSNM,
     &                 POA1,POATC1,POA2,PLPBUF,KLENB,KLENTCB,PBUF)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NFLEVL   ,NG3D1N   ,
     &            NSPOLEG  ,NTCMAX   ,NTMAX    ,NLED1    ,NLED2    ,
     &            NLED3    ,NLEDTC2  ,NLEDTC3  ,NLEDTC4  ,NLED4    ,
     &            NLED5
      USE YOMCT0   , ONLY : LIOLPOL  ,LIOFOU1  ,LWRTC
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMFP4   , ONLY : NGT1FP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NDGLU
      USE YOMLEG   , ONLY : RPNM     ,RW       ,NPMT
      USE YOMMP    , ONLY : NPSP
      USE YOMGTCB  , ONLY : NLENGTCB ,GTCBUF   ,NSTAGTCB

#ifdef DOC

!**** *LTDIR* - Control of Direct Legendre transform step

!     Purpose.
!     --------
!        Tranform from Fourier space to spectral space, compute
!        vorticity and divergence.

!**   Interface.
!     ----------
!        *CALL* *LTDIR(...)*

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KM     - zonal wavenumber
!                              KMLOC  - local zonal wavenumber
!                              PSIA   - work space
!                              PAIA   - work space
!                              PSIATC - work space
!                              PAIATC - work space
!                              PLEPO  - work space
!                              PLEPOTC- work space 
!                              PEPSNM - work space
!                              POA1   - work space
!                              POATC1 - work space
!                              POA2   - work space
!                              PLPBUF - IO buffer
!                              KLENB  - first dimension of PBUF
!                              PBUF   - IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         PRLE2   - prepares the Legendre polonymials for truncation NTMAX.
!         PRLETC2 - prepares the Legendre polonymials for any truncation
!         PREPSNM - prepare REPSNM for wavenumber KM
!         PRFI2   - prepares the Fourier work arrays for model variables.
!         PRFITC2 - prepares the Fourier work arrays for transmission 
!                   coefficients.
!         LDFOU2  - computations in Fourier space
!         LEDIR   - direct Legendre transform
!         LETCDIR - direct Legendre transform for transmission coefficients.
!         LDSPC2  - computations in spectral space
!         UPDSP   - updating of spectral arrays (fields)
!         UPDSPT  - updating of spectral arrays (tendencies)
!         UPDSPFP - updating of spectral arrays (full-pos)
!         UPDSPTC - updating of spectral arrays (transmission coefficients).

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified 93-03-19 D. Giard - CDCONF='T' for tendencies
!        Modified 93-11-18 M. Hamrud - use only one Fourier buffer
!        Modified 94-04-06 R. El khatib Full-POS implementation
!        M.Hamrud  : 94-11-01 New conf 'G' - vor,div->vor,div
!                             instead of u,v->vor,div
!        MPP Group : 95-10-01 Support for Distributed Memory version
!        K. YESSAD (AUGUST 1996): 
!               - Legendre transforms for transmission coefficients.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PSIA(0:NLED1,NLED2),       PAIA(0:NLED1,NLED2)
      REAL PSIATC(0:NLED1,NLEDTC2),   PAIATC(0:NLED1,NLEDTC2)
      REAL PLEPO(NLED3,0:NLED1)
      REAL PLEPOTC(NLEDTC3,0:NLED1)
      REAL PEPSNM(0:NTMAX+2)
      REAL POA1(NLED4,NLED2),         POA2(NLED4,NLED5)
      REAL POATC1(NLEDTC4,NLEDTC2)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL PBUF(KLENB,NDGL)
      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       1.    PREPARE LEGENDRE POLONOMIALS AND EPSNM
!              --------------------------------------

      LLWRTC=
     & LWRTC.AND.(CDCONF.EQ.'A').AND.(KM.LE.NTCMAX).AND.(NSTEP.EQ.0)

      CALL PRLE2(KM,PLEPO,PLPBUF)
      IF (LLWRTC) THEN 
        IDGLU=NDGLU(KM)
        IPMTC=NPMT(KM)+(NTMAX-NTCMAX)
        CALL PRLETC2(KM,NTCMAX,NDGL,NDGNH,NLED1,NLEDTC3
     &     ,NSPOLEG,LIOLPOL,NBLIOLP,NIOBFLP,NIOLPOL
     &     ,IDGLU,IPMTC,RW,RPNM,PLPBUF,PLEPOTC)
      ENDIF

      CALL PREPSNM(KM,KMLOC,PEPSNM)

!     ------------------------------------------------------------------

!*       2.    PREPARE WORK ARRAYS.
!              --------------------

      CALL PRFI2(CDCONF,KM,KMLOC,LIOFOU1,PAIA,PSIA,KLENB,PBUF)
      IF (LLWRTC) THEN
!        ------------------------
!        IO scheme not yet coded.
        LLIO=.FALSE.
!        ------------------------
        CALL PRFITC2(LLIO,KM,NSTAGTCB,KLENTCB,NLENGTCB
     &   ,GTCBUF,ZTCBUF,PAIATC,PSIATC)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    FOURIER SPACE COMPUTATIONS.
!              ---------------------------

      CALL LDFOU2(CDCONF,KM,PAIA,PSIA)

!     ------------------------------------------------------------------

!*       4.    DIRECT LEGENDRE TRANSFORM.
!              --------------------------

      IF(CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
        IFC=NG3D1N*2*NFLEVL+2*NPSP
      ELSEIF(CDCONF.EQ.'B')THEN
        IFC=NG3D1P*2*NFLEVL+2*NPSP
      ELSEIF(CDCONF.EQ.'C')THEN
        IFC=NG3D1M*2*NFLEVL+2*NPSP
      ELSEIF(CDCONF.EQ.'P')THEN
        IFC=2*NGT1FP
      ELSE
        CALL ABOR1(' LTDIR - UNKNOWN CONFIGURATION ')
      ENDIF
      CALL LEDIR(KM,IFC,PAIA,PSIA,POA1,PLEPO)
      IF (LLWRTC) THEN
        IFCTC=NLEDTC2
        IDGLU=NDGLU(KM)
        CALL LETCDIR(KM,IFCTC,NTCMAX,NDGNH,NLED1,NLEDTC3,NLEDTC4
     &   ,IDGLU
     &   ,PLEPOTC,PAIATC,PSIATC,POATC1)
      ENDIF

!     ------------------------------------------------------------------

!*       5.    COMPUTE VORTICITY AND DIVERGENCE.
!              ---------------------------------

      CALL LDSPC2(CDCONF,KM,PEPSNM,POA1,POA2)

!     ------------------------------------------------------------------

!*       6.    UPDATE SPECTRAL ARRAYS.
!              -----------------------

      IF (CDCONF.EQ.'T') THEN
        CALL UPDSPT(CDCONF,KM,POA1,POA2)
      ELSEIF (CDCONF.EQ.'P') THEN
        CALL UPDSPFP(KM,POA1,POA2)
      ELSE
        CALL UPDSP(CDCONF,KM,POA1,POA2)
      ENDIF
      IF (LLWRTC) THEN
        CALL UPDSPTC(KM,POATC1)
      ENDIF 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTDIR
