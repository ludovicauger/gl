SUBROUTINE WRMLPPG(CDCONF)

!**** *WRMLPPG*  - writes out the model level fields in GRIB

!     Purpose.
!     --------
!     Write out the model level fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLPPG(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   MODNSEC - modify GRIB headers
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-20 (From WRMLPP, exclude ARPEGE files)
!       Modified : 94-04-26 M.Hamrud (introduction of MODNSEC)
!       Modified : 94-06-13 C.Temperton (spectral RT option)
!       Modified : 94-06-20 M.Hamrud ( upper air grid-point file)
!       Modified : 95-02-08 M.Fisher (write random background vectors
!                                     and eigenvectors of the Hessian)
!       Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!       Modified : 95-10-20 M.Hamrud (Interface block for EXTGPF)
!       Modified : 95-10-20 M.Hamrud (Merge with DM version)
!       Modified : 96-03    A. Untch (grid-point prognostic ozone (EC))
!       Modified : 96-10-09 F. Rabier (add timestep in PP of increments)
!       Modified : 97-01-31 M. Fisher write vectors for the SKF
!       Modified : 97-10-14 G. Mozdzynski support mpi-io
!       Modified : 98-06-03 E. Holm (spectral prognostic ozone (EC))
!       Modified : 99-05-06 D.Dent  (constrain cloud field range)
!    R. El Khatib : 99-12-28 remove poles rows
!       Modified : 00-02-16 T. Stockdale (seasonal stream)
!       Modified : 99-03-26 P. Viterbo (surface tiling)
!       Modified : 00-09-01 D.Dent: convert from MPE to MPL
!       Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                         parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,MYSETV   ,&
            &NSTROUT  ,NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,&
            &NPTRLL   ,NBSETLEV ,NVMODIST ,NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,&
            &NPRTRW   ,LSPRT    ,LOBSC1   ,&
            &NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDGLG     ,NFLEVG   ,NFTHER   ,&
            &NPROMA   ,NFGPUA   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,&
            &NS3D     ,NS2D     ,NDGSA   ,&
            &LGPUA    ,LGPQ     ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPO3
USE YOMGC    , ONLY : OROG
USE YOMDPHY  , ONLY : NGP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPSP     ,SPOR
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,&
            &CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,&
            &CFNSKFY  ,CFNSKFZ  ,LINC     ,NFDBREF  ,NLPATH
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   ,NGPTOTG
USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,&
            &LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,&
            &LTWCGL
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,&
            &NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBAT   ,&
            &NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,NGRBSWL1 ,&
            &NGRBSD   ,NGRBLSP  ,NGRBCP   ,NGRBSF   ,NGRBLNSP ,&
            &NGRBD    ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,NGRBE    ,&
            &NGRBSWL3 ,NGRBSRC  ,NGRBO3   ,NGRBRO   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFSR  ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRBMX2T ,NGRBMN2T ,NSTREAM  ,NSYSTEM  ,&
            &NMETHOD
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMPPC   , ONLY : M2DGGP   ,M3DSPM   ,M3DGGM   ,NO2DGG   ,&
            &NO3DSPM  ,NO3DGGM  ,LRSUP
USE YOMNMIA  , ONLY : NVMODT   ,NTIDL    ,NTIDMAX  ,LNMIRQ   ,LEXTIDE
USE YOMNMIB  , ONLY : TIDE
USE YOMGPUAB , ONLY : GPUABUF
USE YOMSKF   , ONLY : MSKFVEC  ,LTWSKFY  ,LTWSKFZ
USE YOECLDP  , ONLY : RLMIN    ,RAMIN
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISETVALFDB
INTEGER_M, EXTERNAL :: ISRCHEQ
INTEGER_M, EXTERNAL :: IWRITEFDB


CHARACTER*1 CDCONF
CHARACTER*1 CLMODE

REAL_B,ALLOCATABLE :: ZFPDAT(:,:)
REAL_B,ALLOCATABLE :: ZREAL(:,:)
REAL_B, ALLOCATABLE :: ZGP(:,:)
INTEGER_M :: IFLDPT(NGP)
INTEGER_M :: IFLDGB(NGP)
INTEGER_M :: IFLDPTU(NFGPUA)
INTEGER_M :: IGRIBIOGG(2,MAX(NO2DGG+1,NFGPUA))
INTEGER_M :: IGRIBIOSH(4,NS3D*NFLEVG+NS2D)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IBIT, IBSET, IBYTE, &
             &IDAY, IDAYTD, IDIM, IEF, IEND, IERR, &
             &IF, IFIELDST, IFLDOUT, IFOUND, IFPT, IGGMAX, &
             &IGRIBCD, IHOUR, IHOURTD, &
             &II, IINC, IJUMP, ILEN, ILENCH,  ILENG, &
             &ILENIN, ILENLO, ILENRE, ILEVEL, ILEVELO, &
             &ILEVLC, ILOCLV, ILPT, IMIN, IMONTHTD, &
             &IMTS, IND, INF, INUMFLD, IPAR,  &
             &IPCT, IPOS, IPROCA, IPT, IPTA, IPTI, IPTL, &
             &IPTO3, IPTQ, IPTS, IRCV, IROUND, IRSERV, &
             &ISEC, ISHMAX, ISND, ISP, IST, ISTAT, &
             &ITAG, IVAR, IWORD, IYEARTD, &
             &IZZ, J, JA, JCODE, JF, JFLOOP, &
             &JGL, JL, JLEV, JM, JN, JROF, JSTGLO, JVAR, IMUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDAT, LLWRITETIDAL, LLWRSURF

!     LOCAL REAL SCALARS
REAL_B :: ZSCALE, ZZSCALE, ZD1, ZD2, ZD3, ZD4

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

!*       1.1   PREPARE FDB

IF(NOUTTYPE == 2) THEN
   CALL PREPFDB
ENDIF
CLMODE='w'

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------



!*       2.1 Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset

ISHMAX = 0
IF(NO3DSPM > 0) THEN

!     VORTICITY.

  IGRIBCD = NGRBVO
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF

!     DIVERGENCE.

  IGRIBCD = NGRBD
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF


!     THERMODYNAMIC VARIABLES.

!     Skip postprocessing of temperature if the spectral variable is RT

  IF (LSPRT) THEN
    IVAR = 2
  ELSE
    IVAR = 1
  ENDIF
  DO JVAR=IVAR,NFTHER
    IF (JVAR == 1) THEN
      IPAR = NGRBT
    ELSEIF (JVAR == 2) THEN
      IPAR = NGRBQ
    ELSEIF (JVAR == 3.AND. LSPO3) THEN
      IPAR = NGRBO3
    ELSE
      IPAR = 999
    ENDIF

    IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IPAR) <= NO3DSPM) THEN
      DO JLEV=1,NFLEVG
        ISHMAX = ISHMAX+1
        IGRIBIOSH(1,ISHMAX) = IPAR
        IGRIBIOSH(2,ISHMAX) = JLEV
        IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
        IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
      ENDDO
    ENDIF
  ENDDO

!     SURFACE PRESSURE.

  IGRIBCD = NGRBLNSP
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = IGRIBCD
    IGRIBIOSH(2,ISHMAX) = 1
    IGRIBIOSH(3,ISHMAX) = NBSETSP
    IGRIBIOSH(4,ISHMAX) = 1
  ENDIF

!     SPECTRAL OROGRAPHY.

  IGRIBCD = NGRBZ
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = IGRIBCD
    IGRIBIOSH(2,ISHMAX) = 1
    IGRIBIOSH(3,ISHMAX) = NBSETSP
    IGRIBIOSH(4,ISHMAX) = 1
  ENDIF

! For each of the spectral fields contained in my processor, send them
! to the respective output processor

  ALLOCATE(ZFPDAT(NSPEC2,ISHMAX))

  DO JF=1,ISHMAX
    IGRIBCD = IGRIBIOSH(1,JF)
    ILEVEL = IGRIBIOSH(2,JF)
    IBSET  = IGRIBIOSH(3,JF)
    ILOCLV = IGRIBIOSH(4,JF)
    IF( IBSET == MYSETV )THEN
      IF    ( IGRIBCD == NGRBZ )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPOR(J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBT )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPT(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBQ )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPQ(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBO3 )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPO3(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBVO )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPVOR(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBLNSP )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPSP(J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBD )THEN
        DO J=1,NSPEC2
          ZFPDAT(J,JF) = SPDIV(ILOCLV,J)
        ENDDO
      ELSE
        WRITE(NULERR,'(A,I6)')' WRMLPPG: SH INVALID IGRIBCD ',IGRIBCD
        CALL ABOR1(' WRMLPPG: SH INVALID IGRIBCD ')
      ENDIF
    ENDIF
  ENDDO
  CALL WROUTSPGB(ZFPDAT,ISHMAX,IGRIBIOSH,'m')
  DEALLOCATE(ZFPDAT)
ENDIF

!      -----------------------------------------------------------

LLWRSURF = .NOT.(LTWBGV.OR.LTWCGL.OR.LTWSKFY.OR.LTWSKFZ) .AND.&
     &(LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.NCONF == 131)

ALLOCATE (ZGP(NPROMA,MAX(NGP,NFGPUA)))

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( LLWRSURF ) THEN



!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1
  IPTS = NGPTOT
  ILPT = NGPTOT

  INUMFLD = NMAXGCOD
  IPT     = 0
  IGGMAX=0
  DO JCODE=1,NO2DGG
    IGRIBCD = M2DGGP(JCODE)
    IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,IGRIBCD)
    IF(IPOS <= INUMFLD) THEN
      IPT = IPT+1
      IFLDPT(IPT) = NFLDPTP(IPOS)
      IFLDGB(IPT) = IGRIBCD
      IGGMAX = IGGMAX+1
      IGRIBIOGG(1,IGGMAX) = IGRIBCD
    ELSE
      IF(IGRIBCD /= NGRBZ) THEN
        WRITE(NULOUT,'(A,I4,A)') ' WRMLPP - GRIB CODE ',IGRIBCD,' NOT FOUND '
      ELSE
      ENDIF
    ENDIF
  ENDDO
  IGRIBCD = NGRBZ
  IFOUND  = ISRCHEQ(NO2DGG,M2DGGP,1,IGRIBCD)
  IF(IFOUND <= NO2DGG) THEN
    IGGMAX = IGGMAX+1
    IGRIBIOGG(1,IGGMAX) = IGRIBCD
  ENDIF
  IGRIBIOGG(2,:) = 0

  IFIELDST = IPT
  ALLOCATE(ZREAL(NGPTOT,IGGMAX))

  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)
    IF( IGRIBCD == NGRBZ )THEN
      DO JROF=1,NGPTOT
        ZREAL(JROF,JF) = OROG(JROF)
      ENDDO
    ELSE
      II=0
      IPCT=1
      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IF( GPPBUF%IPACK == 1 )THEN
          DO J=JSTGLO,JSTGLO+IEND-IST
            ZREAL(J,JF)=GPPBUF%GPBUF(II*NPROMA+(IFLDPT(JF)-1)*IEND+J-JSTGLO+1)
          ENDDO
          II=II+GPPBUF%IFIELDS
        ELSE
          CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)
          DO J=JSTGLO,JSTGLO+IEND-IST
            ZREAL(J,JF)=ZGP(J-JSTGLO+1,IFLDPT(JF))
          ENDDO
        ENDIF
      ENDDO
    ENDIF

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

    ZD1 = RDAW(1)
    ZD2 = RDAW(2)
    ZD3 = RDAW(3)
    ZD4 = RDAW(4)
    IF = JF
    IF    (IFLDGB(IF) == NGRBSWL1 ) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD1)
    ELSEIF(IFLDGB(IF) == NGRBSD  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBLSP ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBCP  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBSF  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBSWL2) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD2)
    ELSEIF(IFLDGB(IF) == NGRBSR  ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(IF) == NGRBE   ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBSWL3) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD3)
    ELSEIF(IFLDGB(IF) == NGRBSRC ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBRO  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBSWL4) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD4)
    ELSEIF(IFLDGB(IF) == NGRBCSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBLSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(IF) == NGRBFSR ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(IF) == NGRBSDOR) THEN
      ZSCALE = _ONE_/RG
    ELSE
      ZSCALE = _ONE_
    ENDIF
    IF(ZSCALE /= _ONE_) THEN
      DO J=IFPT,ILPT
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

  CALL WROUTGPGB(ZREAL,NGPTOT,NGPTOTG,IGGMAX,IGRIBIOGG,'s',CLMODE)
  DEALLOCATE(ZREAL)

ENDIF


!      -----------------------------------------------------------

!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

IF (LGPUA) THEN


!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1
  IPTS = NGPTOT
  ILPT = NGPTOT

  IPTQ  = -99999
  IPTO3 = -99999
  IPTL  = -99999
  IPTI  = -99999
  IPTA  = -99999
  IPT = 1
  IF (LGPQ) THEN
    IPTQ = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPO3) THEN
    IPTO3 = IPT
    IPT   = IPT+NFLEVG
  ENDIF
  IF (LGPL) THEN
    IPTL = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPI) THEN
    IPTI = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPA) THEN
    IPTA = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IGGMAX = 0
  DO JCODE=1,NO3DGGM
    IGRIBCD = M3DGGM(JCODE)
    IF    (IGRIBCD == NGRBQ   ) THEN
      IPT = IPTQ-1
    ELSEIF(IGRIBCD == NGRBO3 ) THEN
      IPT = IPTO3-1
    ELSEIF(IGRIBCD == NGRBCLWC) THEN
      IPT = IPTL-1
      ZSCALE=RLMIN
    ELSEIF(IGRIBCD == NGRBCIWC) THEN
      IPT = IPTI-1
      ZSCALE=RLMIN
    ELSEIF(IGRIBCD == NGRBCC  ) THEN
      IPT = IPTA-1
      ZSCALE=RAMIN
    ELSE
      WRITE(NULERR,'('' WRMLPPG - GRIB CODE UNKNOWN '')')
      WRITE(NULERR,'('' GRIB CODE = '',I3.3)') IGRIBCD
      CALL ABOR1('WRMLPPG: ABOR1 CALLED')
    ENDIF
    DO JLEV=1,NFLEVG
      IGGMAX = IGGMAX+1
      IPT    = IPT+1
      IFLDPTU(IGGMAX) = IPT
      IGRIBIOGG(1,IGGMAX) = IGRIBCD
      IGRIBIOGG(2,IGGMAX) = JLEV
    ENDDO
  ENDDO

  IFIELDST = IGGMAX
  IJUMP    = MIN(NGPTOT,NPROMA)
  ALLOCATE(ZREAL(NGPTOT,IGGMAX))

  DO JF=1,IFIELDST
    IGRIBCD = IGRIBIOGG(1,JF)
    ILEVEL  = IGRIBIOGG(2,JF)
    II=0
    IPCT=1
    DO JSTGLO=1,NGPTOT,NPROMA
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      IF( GPUABUF%IPACK == 1 )THEN
        DO J=JSTGLO,JSTGLO+IEND-IST
          ZREAL(J,JF)=GPUABUF%GPBUF(II*NPROMA+(IFLDPTU(JF)-1)*IEND+J-JSTGLO+1)
        ENDDO
        II=II+GPUABUF%IFIELDS
      ELSE
        CALL SC2RDG(GPUABUF,IPCT,JSTGLO,IST,IEND,ZGP)
        DO J=JSTGLO,JSTGLO+IEND-IST
          ZREAL(J,JF) = ZGP(J-JSTGLO+1,IFLDPTU(JF))
        ENDDO
      ENDIF
    ENDDO

    IF(IGRIBCD == NGRBCC.OR.&
      &IGRIBCD == NGRBCLWC.OR.&
      &IGRIBCD == NGRBCIWC) THEN
!                 prevent small values falling outside physical range
      ZZSCALE=_ONE_/ZSCALE
      DO J=1,NGPTOT
        IZZ=ZREAL(J,JF)*ZZSCALE
        ZREAL(J,JF)=IZZ*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

!*       5.3   WRITE FIELDS

  CALL WROUTGPGB(ZREAL,NGPTOT,NGPTOTG,IGGMAX,IGRIBIOGG,'m',CLMODE)
  DEALLOCATE(ZREAL)

ENDIF

IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)

!     ---------------------------------------------------------------

RETURN
END SUBROUTINE WRMLPPG
