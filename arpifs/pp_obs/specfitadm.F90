SUBROUTINE SPECFITADM

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMLUN   , ONLY : NULOUT
USE YOMXFU   , ONLY : LXFU     ,LXCLS    ,LXTTCLS
USE YOMDIM   , ONLY : NSPEC2   ,NFPASS   ,LSPQ     ,LSPL     ,LSPI     ,&
           &LSPA     ,NFLEVG   ,LSPO3    ,NPROMA   ,LGPUA    ,NGPBLKS
USE YOMDPHY  , ONLY : NVSF     ,NVRS
USE PTRGPD   , ONLY : MVARSF
USE PTRGP0   , ONLY : MRESVR0  ,MTRENU0  ,MTSLNU0 
USE YOMCT0   , ONLY : LELAM    ,LNHDYN   ,LRPLANE  ,LSPRT
USE YOMGEM   , ONLY : NGPTOT
USE YOMAFN   , ONLY : TFP_LNSP ,TFP_FIS  ,TFP_U    ,TFP_V    ,TFP_T    ,&
           &TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_SCVA ,TFP_PSI  ,&
           &TFP_KHI  ,TFP_PD   ,TFP_VW   ,TFP_WWS  ,TFP_VD   ,TFP_O3MX
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGC    , ONLY : GM       ,OROG
USE YOMOMPDIST , ONLY : LOMPDIST, GPP
USE YOMGPPB  , ONLY : GPPBUF
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXTN    ,MXTX     ,MXTCLS
USE YOMCFU   , ONLY : LCUMFU

#ifdef DOC

!**** *SPECFITADM*  - spectral fit of dynamic fields from FA.
!                     and altitude correction on surface fields
!                     DM version of SPECFITASM.

!     Purpose.
!     --------
!        To spectrally fit the grid-point pre-processed dynamic data
!        and write them as spectral coefficients in file ARPEGE (or ALADIN),
!        so that SUSPEC (or SUESPEC) can be used after.
!        Altitude correction is done on surface fields which need it.

!**   Interface.
!     ----------
!        *CALL* *SPECFITADM*

!        Explicit arguments :
!        --------------------
!               None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        Spectral transforms routines
!           REESPE,EREESPE,SPEREE,ESPEREE,UVSPE
!        Is called by SUINIF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        K. YESSAD *METEO-FRANCE* after routines
!         SPECFITASM (prev. named SPECFITA) of RYAD EL KHATIB *METEO-FRANCE*
!         SUSPECADM and WRMLPPADM of MPP VALPARAISO team (*METEO-FRANCE*)

!     Modifications.
!     --------------
!        ORIGINAL : 97-06-12
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code.
!        R. El Khatib : 97-12-24 : fully rewritten for efficiency of DM
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of .FALSE. in 'CALL SPEREE'.
!        R. El Khatib : 98-08-31 : adiabatic pp.
!        H. HADDOUCH : 99-11-26 : Ozone pp.
!        R. El Khatib : 00-08-18 derived types
!        R. El Khatib : 01-08-07 Pruning options
!        R. El Khatib : 02-02-19 Substantial re-write to escape a MP barrier
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     IGPSP    : pointers for gridpoint surface pressure     
!     IGPU     : pointers for gridpoint zonal wind     
!     IGPV     : pointers for gridpoint meridional wind     
!     IGPT     : pointers for gridpoint temperature
!     IGPQ     : pointers for gridpoint specific humidity     
!     IGPL     : pointers for gridpoint liquid water     
!     IGPI     : pointers for gridpoint solid water    
!     IGPA     : pointers for gridpoint cloudiness     
!     IGPSV    : pointers for gridpoint passive spectral scalars     
!     IGPPD    : pointers for gridpoint NH pressure departure     
!     IGPVD    : pointers for gridpoint NH vertical divergence     
!     IGPWW    : pointers for gridpoint NH true surface velocity
!     IGPOR    : pointers for gridpoint interpolated orography
!     IFLDGP   : number of gridpoint pseudo-spectral fields to read
!     IMAXFLDS : number of pronostic spectral fields

!     ZGPOR, ZFTOR : not fitted, fitted interpolated surface geopotential
!     ZGPFI : not fitted output surface geopotential (fitted one is OROG)

CHARACTER*8 CLCONF
CHARACTER*4,  ALLOCATABLE :: CLGPPREF(:)
CHARACTER*12, ALLOCATABLE :: CLGPSUFF(:)

LOGICAL :: LLHFP, LLFIRST, LLINOR, LLSPOR

INTEGER_M :: IFILE, IFLDGP, IGPA, IGT1, IGPI, IGPL, IGPOR, IGPPD, IGPQ, IPCT,&
            &IGPSP, IGPSV, IGPT, IGPU, IGPV, IGPWW, JLEV, JROF, JVAR, IEND,&
            &IGPO3, IDUMMY,IVAR, IGPVD, IMAXFLDS, JF, JBLK, IOFF, JKGLO, IST,&
            & INTOROG, IINTST0
INTEGER_M :: ILEVS(NFLEVG)
INTEGER_M, ALLOCATABLE :: IGPLEV(:)

REAL_B :: ZDIFMAX, ZDTSGDZ, ZMAXPHI
REAL_B :: ZGPOR(NGPTOT), ZFTOR(NGPTOT), ZGPFI(NGPTOT)
REAL_B :: ZDIFINT(NGPTOT), ZDIFOUT(NGPTOT), ZDIF(NGPTOT)
REAL_B :: Z1SGM(NGPTOT), ZREEL(NGPTOT), ZSPEC(NSPEC2)
REAL_B :: ZGPP(NPROMA,GPPBUF%IFIELDS), ZXFU(NPROMA,XFUBUF%IFIELDS)
REAL_B, ALLOCATABLE :: ZGPFIELDS(:,:)


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "sugridf.h"
END INTERFACE

!      -----------------------------------------------------------

!*       1.    SETUP POINTERS & DIMENSIONS
!              ---------------------------

!        1.1 Model spectral pronostic fields

CLCONF(1:1)='0'
LLHFP=.TRUE.
CALL INI2SCAN2M(CLCONF(1:1),LLHFP,IGT1,IGPU,IGPV,IGPSP,IGPT,IGPQ,IGPO3,IGPL,&
 &IGPI,IGPA,IGPPD,IGPVD,IGPSV,IDUMMY,IDUMMY,IDUMMY,IFLDGP,IDUMMY,IDUMMY)
IF (LNHDYN) THEN
! surface vertical velocity :
  IFLDGP=IFLDGP+1
  IGPWW=IFLDGP
ENDIF

IMAXFLDS=IFLDGP

!        1.2 Interpolated model surface geopotential

IFLDGP=IFLDGP+1
IGPOR=IFLDGP


!*       2.    ALLOCATE ARRAYS & SETUP DESCRIPTORS
!              -----------------------------------

!        2.0 Preparations

ALLOCATE(ZGPFIELDS(NGPTOT,IFLDGP))
ALLOCATE(CLGPPREF(IFLDGP))
ALLOCATE(CLGPSUFF(IFLDGP))
ALLOCATE(IGPLEV(IFLDGP))
DO JLEV=1,NFLEVG
  ILEVS(JLEV)=JLEV
ENDDO

!        2.1 Model spectral pronostic fields

!     U & Khi :   
CLGPPREF(IGPU:IGPU+NFLEVG-1)='S   '
IGPLEV  (IGPU:IGPU+NFLEVG-1)=ILEVS(1:NFLEVG)
IF (.NOT.LELAM) THEN
  CLGPSUFF(IGPU:IGPU+NFLEVG-1)=TFP_U%CLNAME(1:12)
ELSE
  CLGPSUFF(IGPU:IGPU+NFLEVG-1)=TFP_U%CLNAME(1:12)
ENDIF

!     V & Psi :   
CLGPPREF(IGPV:IGPV+NFLEVG-1)='S   '
IGPLEV  (IGPV:IGPV+NFLEVG-1)=ILEVS(1:NFLEVG)
IF (.NOT.LELAM) THEN
  CLGPSUFF(IGPV:IGPV+NFLEVG-1)=TFP_V%CLNAME(1:12)
ELSE
  CLGPSUFF(IGPV:IGPV+NFLEVG-1)=TFP_V%CLNAME(1:12)
ENDIF

!     Surface pressure : 
CLGPPREF(IGPSP)=TFP_LNSP%CLNAME(1:4)
CLGPSUFF(IGPSP)=TFP_LNSP%CLNAME(5:)
IGPLEV  (IGPSP)=1

!     Temperature : 
CLGPPREF(IGPT:IGPT+NFLEVG-1)='S   '
IGPLEV  (IGPT:IGPT+NFLEVG-1)=ILEVS(1:NFLEVG)
CLGPSUFF(IGPT:IGPT+NFLEVG-1)=TFP_T%CLNAME(1:12)

!     Passive scalars : 
IF (NFPASS > 0) THEN
  DO JVAR=1,NFPASS
    IVAR=IGPSV+(JVAR-1)*NFLEVG
    CLGPPREF(IVAR:IVAR+NFLEVG-1)='S   '
    IGPLEV  (IVAR:IVAR+NFLEVG-1)=ILEVS(1:NFLEVG)
    CLGPSUFF(IVAR:IVAR+NFLEVG-1)=TFP_SCVA(JVAR)%CLNAME(1:12)
  ENDDO
ENDIF

!     Humidity : 
IF (LSPQ) THEN
  CLGPPREF(IGPQ:IGPQ+NFLEVG-1)='S   '
  IGPLEV  (IGPQ:IGPQ+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPQ:IGPQ+NFLEVG-1)=TFP_Q%CLNAME(1:12)
ENDIF

!     Liquid water : 
IF (LSPL) THEN
  CLGPPREF(IGPL:IGPL+NFLEVG-1)='S   '
  IGPLEV  (IGPL:IGPL+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPL:IGPL+NFLEVG-1)=TFP_W%CLNAME(1:12)
ENDIF

!     Ice : 
IF (LSPI) THEN
  CLGPPREF(IGPI:IGPI+NFLEVG-1)='S   '
  IGPLEV  (IGPI:IGPI+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPI:IGPI+NFLEVG-1)=TFP_S%CLNAME(1:12)
ENDIF

!    Ozone : 
IF (LSPO3) THEN
  CLGPPREF(IGPO3:IGPO3+NFLEVG-1)='S   '
  IGPLEV  (IGPO3:IGPO3+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPO3:IGPO3+NFLEVG-1)=TFP_O3MX%CLNAME(1:12)
ENDIF

!     Cloud fraction : 
IF (LSPA) THEN
  CLGPPREF(IGPA:IGPA+NFLEVG-1)='S   '
  IGPLEV  (IGPA:IGPA+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPA:IGPA+NFLEVG-1)=TFP_CLF%CLNAME(1:12)
ENDIF

!     NH fields :
IF (LNHDYN) THEN
  CLGPPREF(IGPPD:IGPPD+NFLEVG-1)='S   '
  IGPLEV  (IGPPD:IGPPD+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPPD:IGPPD+NFLEVG-1)=TFP_PD%CLNAME(1:12)
! Full levels vertical divergence is read as half level vertical velocity (upper interface)
  CLGPPREF(IGPVD:IGPVD+NFLEVG-1)='S   '
  IGPLEV  (IGPVD:IGPVD+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPVD:IGPVD+NFLEVG-1)=TFP_VW%CLNAME(1:12)
  CLGPPREF(IGPWW)=TFP_WWS%CLNAME(1:4)
  IGPLEV(IGPWW)=1
  CLGPSUFF(IGPWW)=TFP_WWS%CLNAME(5:)
ENDIF

!        2.2 Interpolated model surface geopotential

CLGPPREF(IGPOR)=TFP_FIS%CLNAME(1:4)
CLGPSUFF(IGPOR)=TFP_FIS%CLNAME(5:)
IGPLEV  (IGPOR)=1


!*       2.    READ AND DISTRIBUTE GRID-POINT PRE-PROCESSED FIELDS
!              ---------------------------------------------------

IFILE=5
IST=1
IPCT=1

!        2.1   upper air pseudo-spectral fields

CALL RDPXFA(ZGPFIELDS,CLGPPREF,IGPLEV,CLGPSUFF,IFLDGP,IFILE)
ZGPOR(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPOR)

!        2.2   Surface gridpoint fields

LLFIRST=.TRUE.
LLINOR=.FALSE.
LLSPOR=.FALSE.
CALL SUGRIDF(LLFIRST,IFILE,ZSPEC,LLINOR,LLSPOR)
INTOROG=MVARSF-1+NVSF
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JROF=IST,IEND
    ZGPFI(JROF+JKGLO-1)=ZGPP(JROF,INTOROG)
  ENDDO
ENDDO

!        2.3   Other gridpoint fields

IF (LGPUA) THEN
  CALL SUGRIDU(IFILE)
ENDIF

IF (LCUMFU) THEN
  CALL SUGRCFU(IFILE)
ENDIF

IF (LXFU) THEN
  CALL SUGRXFU(IFILE)
ENDIF


!*       3.    PRE-COMPUTATIONS
!              ----------------

!*       3.2     Convert NH half level vertical velocity into pseudo-vertical divergence

IF (LNHDYN) THEN
  DO JLEV=IGPVD+1,IGPVD+NFLEVG-1
    ZREEL(1:NGPTOT)=-RG*(ZGPFIELDS(1:NGPTOT,JLEV)-&
     &ZGPFIELDS(1:NGPTOT,JLEV-1))
    ZGPFIELDS(1:NGPTOT,JLEV-1)=ZREEL(1:NGPTOT)
  ENDDO
  ZREEL(1:NGPTOT)=-RG*(ZGPFIELDS(1:NGPTOT,IGPWW)-&
   &ZGPFIELDS(1:NGPTOT,IGPVD+NFLEVG-1))
  ZGPFIELDS(1:NGPTOT,IGPVD+NFLEVG)=ZREEL(1:NGPTOT)
  CALL ABOR1('SPECFITADM : NOT READY FOR NH')
!  Need instead of GNHPDVDCONV the computation of d in gridpoint
!  CALL GNHPDVDCONV(PSPSP,PSPT,PSPSPD,PSPSVD,.FALSE.)
ENDIF

!*       3.3     Reduce wind

IF (LRPLANE) THEN
  Z1SGM(1:NGPTOT)=_ONE_/GM(1:NGPTOT)
  DO JLEV=0, NFLEVG-1
    ZGPFIELDS(1:NGPTOT,IGPU+JLEV)=ZGPFIELDS(1:NGPTOT,IGPU+JLEV)*Z1SGM(1:NGPTOT)
    ZGPFIELDS(1:NGPTOT,IGPV+JLEV)=ZGPFIELDS(1:NGPTOT,IGPV+JLEV)*Z1SGM(1:NGPTOT)
  ENDDO
ENDIF

!*       4.    SPECTRAL FITS
!              -------------

!        4.1  spectral pronostic fields

ALLOCATE(GPP(NPROMA,IMAXFLDS,NGPBLKS))
DO JBLK=1,NGPBLKS
  IOFF=(JBLK-1)*NPROMA
  DO JF=1,IMAXFLDS
    DO JROF=1,MIN(NPROMA,NGPTOT-IOFF)
      GPP(JROF,JF,JBLK)=ZGPFIELDS(JROF+(JBLK-1)*NPROMA,JF)
    ENDDO
  ENDDO
ENDDO
CLCONF(8:8)='A'
IF (LELAM) THEN
  CALL ETRANSDIRH(CLCONF)
ELSE
  CALL TRANSDIRH(CLCONF)
ENDIF
! Deallocation of GPP is performed inside (E)TRANSDIRH under condition with OPENMP

!        4.2   Interpolated & output orographies

IF (LELAM) THEN
  ZREEL(:)=ZGPOR(:)
  CALL EREESPE(1,1,ZSPEC,ZREEL) ; CALL ESPEREE(1,1,ZSPEC,ZFTOR)
  ZREEL(:)=ZGPFI(:)  
  CALL EREESPE(1,1,ZSPEC,ZREEL) ; CALL SUOROG(ZSPEC)
ELSE
  ZREEL(:)=ZGPOR(:)
  CALL REESPE(1,1,ZSPEC,ZREEL) ; CALL SPEREE(1,1,ZSPEC,ZFTOR)
  ZREEL(:)=ZGPFI(:)
  CALL REESPE(1,1,ZSPEC,ZREEL) ; CALL SUOROG(ZSPEC)
ENDIF

ZDTSGDZ=RDTDZ1/RG
ZMAXPHI=3000._JPRB*RG

ZDIFINT(:)=ZFTOR(:)-ZGPOR(:)
ZDIFMAX=_ZERO_
DO JROF=1,NGPTOT
  ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFINT(JROF)))
ENDDO
WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED AND '',&
 &''UNFITTED INTERPOLATED OROGRAPHIES : '',F9.2, '' J/kg '')') ZDIFMAX
WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.2,'' J/kg '')') ZMAXPHI
IF (ZDIFMAX > ZMAXPHI) THEN
  WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE '')')
  CALL ABOR1('SPECFITADM : ABOR1 CALLED')
ENDIF
ZDIFINT(:)=ZDTSGDZ*ZDIFINT(:)

ZDIFOUT(:)=OROG(:)-ZGPFI(:)
ZDIFMAX=_ZERO_
DO JROF=1,NGPTOT
  ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFOUT(JROF)))
ENDDO
WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED AND '',&
 &''UNFITTED OUTPUT OROGRAPHIES : '',F9.2, '' J/kg '')') ZDIFMAX
WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.2,'' J/kg '')') ZMAXPHI
IF (ZDIFMAX > ZMAXPHI) THEN
  WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE '')')
  CALL ABOR1('SPECFITADM : ABOR1 CALLED')
ENDIF
ZDIFOUT(:)=ZDTSGDZ*ZDIFOUT(:)

ZDIF(:)=ZFTOR(:)-OROG(:)
ZDIFMAX=_ZERO_
DO JROF=1,NGPTOT
  ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JROF)))
ENDDO
WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED OUTPUT'',&
 &'' AND FITTED INTERPOLATED OROGRAPHIES :  '',F9.2, '' J/kg '')') ZDIFMAX

!        4.3   Vertical corrections for temperatures and save corrected interpolated orography

IINTST0=MRESVR0-1+NVRS
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JROF=IST,IEND
    ZGPP(JROF,MVARSF-1+NVSF)=ZFTOR(JROF+JKGLO-1)
  ENDDO
  IF (LMPHYS) THEN
    DO JROF=IST,IEND
      ZGPP(JROF,IINTST0)=ZGPP(JROF,IINTST0)+ZDIFINT(JROF+JKGLO-1)
      ZGPP(JROF,MTRENU0)=ZGPP(JROF,MTRENU0)+ZDIFOUT(JROF+JKGLO-1)
      ZGPP(JROF,MTSLNU0)=ZGPP(JROF,MTSLNU0)+ZDIFOUT(JROF+JKGLO-1)
    ENDDO
  ENDIF
  CALL SC2WRG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  IF (LXCLS.OR.LXTTCLS) THEN
    CALL SC2RDG(XFUBUF,IPCT,JKGLO,IST,IEND,ZXFU)
    IF (LXCLS) THEN
      DO JROF=IST,IEND
        ZXFU(JROF,MXTCLS)=ZXFU(JROF,MXTCLS)+ZDIFOUT(JROF+JKGLO-1)
      ENDDO
    ENDIF
    IF (LXTTCLS) THEN
      DO JROF=IST,IEND
        ZXFU(JROF,MXTX)=ZXFU(JROF,MXTX)+ZDIFOUT(JROF+JKGLO-1)
        ZXFU(JROF,MXTN)=ZXFU(JROF,MXTN)+ZDIFOUT(JROF+JKGLO-1)
      ENDDO
    ENDIF
    CALL SC2WRG(XFUBUF,IPCT,JKGLO,IST,IEND,ZXFU)
  ENDIF
ENDDO


!*       5.    COMPUTE RT FROM T AND Q
!              -----------------------

IF (LSPRT) THEN
  IF (LELAM) THEN
    CALL ESPECRT(0)
  ELSE
    CALL SPECRTDM(0)
  ENDIF
ENDIF

!*       6.    DEALLOCATIONS
!              -------------

DEALLOCATE(ZGPFIELDS)
DEALLOCATE(CLGPPREF)
DEALLOCATE(CLGPSUFF)
DEALLOCATE(IGPLEV)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPECFITADM
