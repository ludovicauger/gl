SUBROUTINE ELSWA3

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
!            None.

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
!     ------------------------------------------------------------------ 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NGPBLKS  ,NSPEC2  ,NPROMA
USE YOMDIMF  , ONLY : NS3D     ,NFD2D
USE YOMDIMV  , ONLY : NFLEVG   ,NFLEVL
USE YOMGEM  , ONLY  : NGPTOT
USE YOMSPBD  , ONLY : LSPBDC   ,SPA3CPL  ,SPA3BD   ,SPA2CPL  ,SPA2BD
USE YOMCT0   , ONLY : NCONF    ,NSTOP
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NRUBC
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMGFL   , ONLY : GFL
USE YOMGMV   , ONLY : GMV      ,GMVS
USE ELBC0A_MOD,ONLY : LQCPL    ,LCCPL    ,LTENC    ,LALLTC   ,LRDLSG   ,&
 & LESPCPL  ,LSPTENC
USE ELBC0B_MOD,ONLY : NEFRCL   ,NDIMCPL  ,NEDLST   ,NIND_LIST,NIND_LEN ,&
 & YYTGMVCPL,MGMV0    ,YYTGMVSCPL,MGMVS0   ,GMVCPL   ,GMVSCPL  ,GFLCPL ,&
 & GMVSTENC ,GT3SPBUF, GMVUCPL, GMVSUCPL, GFLUCPL, LUNBC
USE ELBC3_MOD, ONLY : NDD01

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) ::  IFLD, JF, JLEV, IIND
INTEGER(KIND=JPIM) ::  ICPL, JIND, IPROMA, JGPBLKS, JFL

REAL(KIND=JPRB) :: ZGT3GMV(NEDLST,NFLEVG,YYTGMVCPL%NDIMT),ZGT3GMVS(NEDLST,YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB) :: ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)
REAL(KIND=JPRB) :: ZGT4GMV(NGPTOT,NFLEVG,YYTGMVCPL%NDIMT),&
  &ZGT4GMVS(NGPTOT,YYTGMVSCPL%NDIMT),ZGT4GFL(NGPTOT,NFLEVG,NDIMCPL)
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

CALL ETRANSINVH(CLCONF)

IF (NRUBC > 0) THEN
  CALL ABOR1('ELSWA3: NRUBC >0  not implemented ')
ENDIF

DO JGPBLKS=1,NGPBLKS

  DO JFL=1,YYTGMVCPL%NDIMT
    DO JLEV=1,NFLEVG
      DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
        IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
        ZGT3GMV(JIND,JLEV,JFL)=GMV(IPROMA,JLEV,MGMV0(JFL),JGPBLKS)
      ENDDO
    ENDDO
  ENDDO
  IF(LUNBC) THEN
    DO JFL=1,YYTGMVCPL%NDIMT
      DO JLEV=1,NFLEVG
        DO JIND=1,NPROMA
          IIND=(JGPBLKS-1)*NPROMA+JIND
          IF(IIND <= NGPTOT) ZGT4GMV(IIND,JLEV,JFL)=&
            &GMV(JIND,JLEV,MGMV0(JFL),JGPBLKS)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  DO JFL=1,YYTGMVSCPL%NDIMT
    DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
      IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
      ZGT3GMVS(JIND,JFL)=GMVS(IPROMA,MGMVS0(JFL),JGPBLKS)
    ENDDO
  ENDDO
  IF(LUNBC) THEN
    DO JFL=1,YYTGMVSCPL%NDIMT
      DO JIND=1,NPROMA
        IIND=(JGPBLKS-1)*NPROMA+JIND
        IF(IIND <= NGPTOT) ZGT4GMVS(IIND,JFL)=GMVS(JIND,MGMVS0(JFL),JGPBLKS)
      ENDDO
    ENDDO
  ENDIF

  ICPL=0
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFLC(JFL)%NCOUPLING==1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT3GFL(JIND,JLEV,ICPL)=GFL(IPROMA,JLEV,YGFLC(JFL)%MP,JGPBLKS)
        ENDDO
      ENDDO
    ELSEIF (YGFLC(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT3GFL(JIND,JLEV,ICPL)=YGFLC(JFL)%REFVALC
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS

! ky: externalisable part of coupling.
CALL EPAK3W(NEDLST,NFLEVG,YYTGMVCPL%NDIMT,YYTGMVSCPL%NDIMT,NDIMCPL,&
 & NDD01,NEFRCL,NSTEP,NSTOP,LQCPL,LCCPL,LTENC,LALLTC,&
 & ZGT3GMV,ZGT3GMVS,ZGT3GFL,GMVCPL,GMVSCPL,GFLCPL)
IF(LUNBC) THEN
  CALL EPAK3W(NGPTOT,NFLEVG,YYTGMVCPL%NDIMT,YYTGMVSCPL%NDIMT,0,&
   & NDD01,NEFRCL,NSTEP,NSTOP,LQCPL,LCCPL,LTENC,LALLTC,&
   & ZGT4GMV,ZGT4GMVS,ZGT4GFL,GMVUCPL,GMVSUCPL,GFLUCPL)
ENDIF

! Fill GMVSTENC with GMVSCPL (both arrays must have the same dimensions in this case).
IF (LTENC) GMVSTENC(:,:,:)=GMVSCPL(:,:,:)

!     1.2    Prepare for spectral nudging

IF (LESPCPL) THEN
  ALLOCATE(ZSP3(NSPEC2,NS3D*NFLEVL+NFD2D))
  ! copy the content of SPA3 and Ps from SPA2 into ZSP3
  IFLD=0
  DO JF=1,NS3D
    DO JLEV=1,NFLEVL
      IFLD=IFLD+1
      ZSP3(1:NSPEC2,IFLD)=SPA3(JLEV,1:NSPEC2,JF)
    ENDDO
  ENDDO
  DO JF=1,NFD2D
    IFLD=IFLD+1
    ZSP3(1:NSPEC2,IFLD)=SPA2(1:NSPEC2,JF)
  ENDDO

  ! ky: externalisable part of spectral nudging.
  CALL EPAK3WSP(NSPEC2,IFLD,LSPTENC,ZSP3,GT3SPBUF)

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

IF (LHOOK) CALL DR_HOOK('ELSWA3',1,ZHOOK_HANDLE)
END SUBROUTINE ELSWA3 
