SUBROUTINE ELSWA3(YDGEOMETRY,YDMODEL,YDFIELDS,YDMTRAJ,KDD01)
!**** ELSWA3
!     ------

!     Purpose. Transferring the spectral state variable to an array
!     -------- holding the grid-point E+I area of all type 0 variables
!              splitted in packets suitable for scan2m scanning
!              and holding <eta star> as spectral coefficients in case
!              radiative upper boundary condition on departure from
!              coupling files is active.

!**   Interface.
!     ----------

!     Explicit arguments :
!     --------------------
!       KDD01:  indicates the part of coupling buffer, where 0 and "t" lbc will be written  (in)

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!      Arpege/Aladin documentation and also documentation of Arpege/IFS.

!     Author.
!     -------
!      Alain Joly, CNRM/GMAP
!      2/10/92, original no-I/O version

!     Modifications.
!     --------------
!      Modified 01-03-19 : G. Radnoti: significant rewriting
!                          to be package-conform: filling GT3BUF done below
!                          the package (true passed to etransinvh means that),
!                          after that only RUBC business + ERDLSGRAD
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      Modified 02-03-22 : A. Bogatchev: remove reference for NFFTCR,NUBLITB,NUBLITD,NSLBR
!      Modified 02-09-30 : P. Smolikova - interface to SC2CGAP for d4 in NH
!      Modified 03-04-03 : P. Termonia: implement Radnoti's new coupling design
!      Modified 03-05-07 : R. Brozkova: read upper air grid-point buffer
!      Modified 03-10-01 : C. Moussy  :  allocation of ZGT3GMV, ZGT3GMVS, ZGT3GFL
!                          and fill them with GMV, GMVS,GFL
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 07-07-04 : R. Radu : optional spectral coupling
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (May 2012): externalisation of coupling.
!      A.bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                            and renamed namelists and functions
!      B. Bochenek (Oct 2013): cubic LBC interpolation
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------ 

USE TYPE_MODEL , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF
USE YOMCT3   , ONLY : NSTEP
USE YEMLBC_INIT,ONLY : LQCPL    ,LCCPL    ,LTENC    ,LALLTC   ,LRDLSG   ,&
 & LESPCPL  ,LSPTENC  ,LUNBC
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
!
USE FIELDS_MOD, ONLY : FIELDS 
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(MODEL), INTENT(INOUT) :: YDMODEL
!
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
!
TYPE(MTRAJ), INTENT(INOUT)    :: YDMTRAJ
INTEGER(KIND=JPIM),INTENT(IN) :: KDD01
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) ::  IFLD, JF, JLEV, JKGLO, JROF, ICEND, IBL
INTEGER(KIND=JPIM) ::  ICPL, JIND, IPROMA, JGPBLKS, JFL

REAL(KIND=JPRB) :: ZGT3GMV(YDGEOMETRY%YRELBC_GEO%NEDLST,YDGEOMETRY%YRDIMV%NFLEVG,YDFIELDS%YRELBC_FIELDS%YYTGMVCPL%NDIMT)
REAL(KIND=JPRB) :: ZGT3GMVS(YDGEOMETRY%YRELBC_GEO%NEDLST,YDFIELDS%YRELBC_FIELDS%YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB) :: ZGT3GFL(YDGEOMETRY%YRELBC_GEO%NEDLST,YDGEOMETRY%YRDIMV%NFLEVG,YDFIELDS%YRELBC_FIELDS%NDIMCPL)
REAL(KIND=JPRB) :: ZGT4GMV(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG,YDFIELDS%YRELBC_FIELDS%YYTGMVCPL%NDIMT)
REAL(KIND=JPRB) :: ZGT4GMVS(YDGEOMETRY%YRGEM%NGPTOT,YDFIELDS%YRELBC_FIELDS%YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB) :: ZGT4GFL(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG,YDFIELDS%YRELBC_FIELDS%NDIMCPL)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3(:,:)

CHARACTER (LEN = 9) :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "epak3w.h"
#include "epak3wsp.h"

#include "abor1.intfb.h"
#include "erdlsgrad.intfb.h"
#include "etransinvh.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSWA3',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, &
  & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
  & YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF,YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
  & YRML_LBC=>YDMODEL%YRML_LBC,YRELBC_FIELDS=>YDFIELDS%YRELBC_FIELDS)

ASSOCIATE( &
 & GMV=>YDFIELDS%YRGMV%GMV, GMVS=>YDFIELDS%YRGMV%GMVS, &
 & NS3D=>YDDIMF%NS3D, NFD2D=>YDDIMF%NFD2D, &
 & NSPEC2=>YDDIM%NSPEC2, NGPBLKS=>YDDIM%NGPBLKS, &
 & NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NRUBC=>YDMODEL%YRML_DYN%YRDYN%NRUBC, NSTOP=>YDRIP%NSTOP)
!     ------------------------------------------------------------------

!     0.     GREETINGS PRINTS OUT
!            --------------------
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' == ELSWA3 == ARPEGE ALADIN COUPLING SET-UP'
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' '

!     ------------------------------------------------------------------

!     1.     GENERAL SETUP
!            -------------

!     1.1    Get grid-point values, and prepare for grid-point coupling

CLCONF='0AA000000'

CALL ETRANSINVH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF,CLCONF, &
  &  YDFIELDS%YRSPEC,YDMTRAJ)
IF (NRUBC > 0) THEN
  CALL ABOR1('ELSWA3: NRUBC >0  not implemented ')
ENDIF

DO JGPBLKS=1,NGPBLKS

  DO JFL=1,YRELBC_FIELDS%YYTGMVCPL%NDIMT
    DO JLEV=1,NFLEVG
      DO JIND=YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1)+1,YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)
        IPROMA=YDGEOMETRY%YRELBC_GEO%NIND_LIST(JIND-YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1),JGPBLKS)
        ZGT3GMV(JIND,JLEV,JFL)=GMV(IPROMA,JLEV,YRELBC_FIELDS%MGMV0(JFL),JGPBLKS)
      ENDDO
    ENDDO
  ENDDO

  DO JFL=1,YRELBC_FIELDS%YYTGMVSCPL%NDIMT
    DO JIND=YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1)+1,YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)
      IPROMA=YDGEOMETRY%YRELBC_GEO%NIND_LIST(JIND-YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1),JGPBLKS)
      ZGT3GMVS(JIND,JFL)=GMVS(IPROMA,YRELBC_FIELDS%MGMVS0(JFL),JGPBLKS)
    ENDDO
  ENDDO

  ICPL=0
  DO JFL=1,YDMODEL%YRML_GCONF%YGFL%NUMFLDS
    IF (YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%NCOUPLING==1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1)+1,YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)
          IPROMA=YDGEOMETRY%YRELBC_GEO%NIND_LIST(JIND-YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT3GFL(JIND,JLEV,ICPL)=YDFIELDS%YRGFL%GFL(IPROMA,JLEV,YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%MP,JGPBLKS)
        ENDDO
      ENDDO
    ELSEIF (YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1)+1,YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)
          IPROMA=YDGEOMETRY%YRELBC_GEO%NIND_LIST(JIND-YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT3GFL(JIND,JLEV,ICPL)=YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%REFVALC
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS
! ky: externalisable part of coupling.
CALL EPAK3W(YDGEOMETRY%YRELBC_GEO%NEDLST,NFLEVG,YRELBC_FIELDS%YYTGMVCPL%NDIMT,&
 & YRELBC_FIELDS%YYTGMVSCPL%NDIMT,YRELBC_FIELDS%NDIMCPL,&
 & KDD01,YRML_LBC%NEFRCL,NSTEP,NSTOP,LQCPL,LCCPL,LTENC,LALLTC,&
 & ZGT3GMV,ZGT3GMVS,ZGT3GFL,YRELBC_FIELDS%GMVCPL,YRELBC_FIELDS%GMVSCPL,YRELBC_FIELDS%GFLCPL)
IF(LUNBC) THEN
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JFL=1,YRELBC_FIELDS%YYTGMVCPL%NDIMT
      DO JLEV=1,NFLEVG
        DO JROF=1,ICEND
          ZGT4GMV(JKGLO+JROF-1,JLEV,JFL)=GMV(JROF,JLEV,YRELBC_FIELDS%MGMV0(JFL),IBL)
        ENDDO
      ENDDO
    ENDDO
    DO JFL=1,YRELBC_FIELDS%YYTGMVSCPL%NDIMT
      DO JROF=1,ICEND
        ZGT4GMVS(JKGLO+JROF-1,JFL)=GMVS(JROF,YRELBC_FIELDS%MGMVS0(JFL),IBL)
      ENDDO
    ENDDO
    ICPL=0
    DO JFL=1,YDMODEL%YRML_GCONF%YGFL%NUMFLDS
      IF (YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%NCOUPLING==1) THEN
        ICPL=ICPL+1
        DO JLEV=1,NFLEVG
          DO JROF=1,ICEND
            ZGT4GFL(JKGLO+JROF-1,JLEV,ICPL)=YDFIELDS%YRGFL%GFL(JROF,JLEV,YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%MP,IBL)
          ENDDO
        ENDDO
      ELSEIF (YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
        ICPL=ICPL+1
        DO JLEV=1,NFLEVG
          DO JROF=1,ICEND
            ZGT4GFL(JIND,JLEV,ICPL)=YDMODEL%YRML_GCONF%YGFL%YCOMP(JFL)%REFVALC
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDDO  ! JKGLO
  CALL EPAK3W(NGPTOT,NFLEVG,YRELBC_FIELDS%YYTGMVCPL%NDIMT,&
   &YRELBC_FIELDS%YYTGMVSCPL%NDIMT,YRELBC_FIELDS%NDIMCPL,&
   &KDD01,YRML_LBC%NEFRCL,NSTEP,NSTOP,LQCPL,LCCPL,LTENC,LALLTC,&
   & ZGT4GMV,ZGT4GMVS,ZGT4GFL,YRELBC_FIELDS%GMVUCPL,YRELBC_FIELDS%GMVSUCPL,YRELBC_FIELDS%GFLUCPL)
ENDIF
! Fill GMVSTENC with GMVSCPL (both arrays must have the same dimensions in this case).
IF (LTENC) YRELBC_FIELDS%GMVSTENC(:,:,:)=YRELBC_FIELDS%GMVSCPL(:,:,:)

!     1.2    Prepare for spectral nudging

IF (LESPCPL) THEN
  ALLOCATE(ZSP3(NSPEC2,NS3D*NFLEVL+NFD2D))
  ! copy the content of SP3D and Ps from SP2D into ZSP3
  IFLD=0
  DO JF=1,NS3D
    DO JLEV=1,NFLEVL
      IFLD=IFLD+1
      ZSP3(1:NSPEC2,IFLD)=YDFIELDS%YRSPEC%SP3D(JLEV,1:NSPEC2,JF)
    ENDDO
  ENDDO
  DO JF=1,NFD2D
    IFLD=IFLD+1
    IF (YDMP%NPSP == 1) THEN
      ZSP3(1:NSPEC2,IFLD)=YDFIELDS%YRSPEC%SP2D(1:NSPEC2,JF)
    ELSE
      ZSP3(1:NSPEC2,IFLD)=HUGE(1._JPRB)
    ENDIF
  ENDDO

  ! ky: externalisable part of spectral nudging.
  CALL EPAK3WSP(NSPEC2,IFLD,LSPTENC,ZSP3,YRELBC_FIELDS%GT3SPBUF)

  DEALLOCATE(ZSP3)
ENDIF

!     ------------------------------------------------------------------

!     2.     CALL ERDLSGRAD
!            --------------

IF (LRDLSG .AND. NCONF==1) THEN
  CALL ERDLSGRAD
ENDIF

!     ------------------------------------------------------------------

!     3.     COMPUTATION OF SPECTRAL GEOPOTENTIAL ON TOP OF ATMOSPHERE
!            ---------------------------------------------------------

IF (NRUBC == 2) THEN
  CALL ABOR1('ELSWA3: NRUBC=2  not implemented ')
ENDIF

!--------------------------------------------------------------------- 

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ELSWA3',1,ZHOOK_HANDLE)
END SUBROUTINE ELSWA3 
