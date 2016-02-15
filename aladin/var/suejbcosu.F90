SUBROUTINE SUEJBCOSU(YDGEOMETRY,KPRT,PCOVTPS,PCOVP,PCOVD,PCOVQ,&
 & KLEV,KNUMB)  

!**** *SUEJBCOSU* - Enforce compactly supported correlations

!     Purpose. Smooth out ghost increments and spectral sampling noise.
!     -------- Additionally, avoid the wrap-around of increments through the
!               Aladin E-zone

!     ----------
!     Interface. CALL SUEJBCOSU(...)
!     ----------

!     Explicit arguments : In     : KPRT     = print level
!     -------------------- In/out : PCOVx    = covariances for parameter x
!                          In     : KLEV     = number of levels in PCOVx
!                          In     : KNUMB    = number of spectral matrices in PCOVx

!     Method.
!     -------
!        Use bi-Fourier transforms to go between power spectra of 
!     horizontal correlations and isotropic bi-periodic covariance structures.
!        Take the square root of the input correlation for the convolution
!     operator in physical space (i.e. for the multiplication in spectral
!     space.
!        Multiply the associated gridpoint structure by a gridpoint mask
!     enforcing compactly supported horizontal correlations. This is
!     equivalent to a convolution in spectral space, i.e. a spectral smoothing.
!        Convolve the resulting function by itself, i.e. square it in spectral
!     space. This guarantees the positive definiteness and compacity of the
!     result, as well as the fidelity to the original correlations inside
!     the mask.
!       (it is not possible to mask the correlation function itself because 
!        this may yield non-positive correlation matrices)

!     The above only applies for compact support level by level. To extend
!     the code to the whole covariance matrix, compact support is needed for 
!     the correlation between all pairs of levels. In other words, instead
!     of applying compact support to the diagonal of the covariance matrices only,
!     apply it to the whole matrix. The approach is to form the symmetric square
!     root of the covariance matrix, then apply the compact support to all
!     pairs of levels of the symmetric square root following the approach above, 
!     and then come back to the covariance matrix. Manipulating the symmetric
!     square root only guarantees positive definite covariance matrices.

!     Due to the symmetry, only the diagonal elements and below need to be
!     calculated explicitly, reducing the calculations by a factor of two.

!     Furthermore, the compact support for the LAM is extended to the
!     multivariate vertical cross-covariances (statistical balances) and to the
!     geostrophic-like horizontal balance operator. The composition of several
!     compactly supported operators (radially symmetric) of respective radii
!     R1, R2, R3 etc... is again compactly supported, with radius R1+R2+R3+...
!     (see Gaspari and Cohn, 1999)

!     Reference. Gaspari & Cohn 1999 (QJRMS), Courtier & al part I 1998
!     ---------  plus some experimentation at GMAP (V. Guidard, 2003)
!     The authors are also thankful to L. Berre and F. Bouttier for fruitful discussions

!     Authors: Claude Fischer and Vincent Guidard  *CNRM/GMAP*
!     --------

!     Modifications :
!     ---------------
!     03-01-21 Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G. Boloni 04-03-05 : correct nproma loop for masking
!     K.Yessad   : Nov 2006  Check that the matrix entering EIGENMD is positive
!       definite.
!     T. Montmerle: May 2011      oopsimization
!     B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!     B. Bochenek (Apr 2015): Phasing: update
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCST   , ONLY : RPI      
USE YEMGEO   , ONLY : YREGEO
USE YOMLAP   , ONLY : YRLAP
USE YEMLAP   , ONLY : YRLEP
USE YEMVARGP , ONLY : ENIL1    ,ENIL2    ,LCORCOSU_AUTO,LCORCOSU_STAT,&
 & LCORCOSU_HBAL, ENILHBAL1, ENILHBAL2, LSTREAM  
USE YOMMP0   , ONLY : NPRCIDS  ,MYSETW   ,MYSETV, NPRTRW   ,NPRTRV
USE YOMTAG   , ONLY : MTAGFCE
USE YOMJG    , ONLY : JB_STRUCT ! STPS, SDIV ,SHUM ,BFACT, SPJB_VARS_INFO
USE YOMGRIB  , ONLY : NGRBO3
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVP(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVD(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVQ(KLEV,KLEV,0:KNUMB-1) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), EXTERNAL :: MYSENDSET
REAL(KIND=JPRB) :: ZCORSP(0:YDGEOMETRY%YRDIM%NSMAX),ZDIF(0:YDGEOMETRY%YRDIM%NSMAX)

REAL(KIND=JPRB), ALLOCATABLE :: ZCOV(:,:,:), ZMAT(:,:), ZVEC(:,:), ZVAL(:), ZVALSQRT(:)
  
INTEGER(KIND=JPIM) :: JLON, JFIL, JLEV1, JLEV2, JJ, JK, JL, JN, IVARMAX, I_KDIM, JM
INTEGER(KIND=JPIM) :: INIL1, INIL2, IDUNX, II, IKSTAR, I_KDIM1, I_KDIM2, I_KDIM_3K, I3K
INTEGER(KIND=JPIM) :: JROC, ISENDSETA, IBFLEN, IMSGLEN, IRECV, ISEND, ITAG
INTEGER(KIND=JPIM) :: IFLDPP, IREST, JROCB, ILF, ISTG, JBLK, JLEV, JROF, IEND
INTEGER(KIND=JPIM) :: ISHAPES(1), ISHAPER(2), INUMLF(NPRTRV)
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC(:)

REAL(KIND=JPRB) :: ZFACT(YDGEOMETRY%YRDIM%NDLON), ZDEL, ZZZ, ZZFACT(YDGEOMETRY%YRGEM%NGPTOT), ZZGP(YDGEOMETRY%YRGEM%NGPTOT),&
 &  ZPI, ZMOVERN
REAL(KIND=JPRB) :: ZZSPEC(YDGEOMETRY%YRDIM%NSPEC2), ZWEIGHT(0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB), ALLOCATABLE :: ZCORSP_3K(:,:), ZZSPEC_3K(:,:), ZZGP_3K(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUFS(:), ZBUFR(:)

LOGICAL :: LLEVI,LLEVN,LLEVZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "edir_trans.h"
#include "einv_trans.h"

#include "abor1.intfb.h"
#include "efill_isotropic.intfb.h"
#include "eigenmd.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "set2pe.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEJBCOSU',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, &
 & NDLON=>YDGEOMETRY%YRDIM%NDLON, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS, &
 & NPROCM=>YDGEOMETRY%YRMP%NPROCM, NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY)

!     ------------------------------------------------------------------
!     Note the links with the notations of Courtier et al 98, part I :
!         zspec is the power spectrum = (2n+1)bn
!              which becomes in Aladin: (2*pi*kstar)bn  after Berre (2000)
!         bn = zspec/(2n+1) is the modal spectrum
!              which becomes in Aladin: zspec/(2*pi*kstar) is the modal spectrum
!         fn = sqrt(2n+1)bn = zspec/sqrt(2n+1) is the representation
!                      with speree(fn)=gridpoint structure
!         fn = sqrt(2*pi*kstar*bn)  is the representation
!                      with esperee(fn)=gridpoint structure for Aladin
!         fgscnm=sqrt( (2n+1)/zspec ) is the inverse square root
!         fgscnm=sqrt( (2*pi*kstar)/zspec ) is the inverse square root in Aladin
!         hn = sqrt(sqrt(2n+1)fn) = sqrt(zspec) is the repr of the convol sqrt
!         hn = sqrt(sqrt(2*pi*kstar)fn) = sqrt(zspec) is the repr of the convol sqrt in Aladin
!         hn * hn = sqrt(2n+1)fn = zspec
!         hn * hn = sqrt(2*pi*kstar)fn = zspec  in Aladin
!     here we want to mask esperee(hn), rebuild zspec = hn^2 then fgscnm
!     -----------------------------------------------------------------

!        0. Initializations
!     -----------------------------------------------------------------

!        0.1 Masking coefficients for grid point structure

ZDEL=SQRT(EDELX*EDELY)
INIL1=NDLUNG+ENIL1/ZDEL
INIL2=NDLUNG+ENIL2/ZDEL
IDUNX=MIN(NDLUXG,NDGUXG)/2
IF ((INIL1<NDLUNG).OR.(INIL2<NDLUNG).OR.(INIL1>IDUNX).OR.(INIL2>IDUNX)&
 & .OR.(INIL1>=INIL2)) CALL ABOR1(' SUEJBCOSU : ILLEGAL ENIL1 OR ENIL2')  
ZFACT(:)=0.0_JPRB
DO JLON=1,INIL1
  ZFACT(JLON)=1.0_JPRB
ENDDO
DO JLON=INIL1+1,INIL2
  ZZZ=(REAL(INIL1,JPRB)-REAL(JLON,JPRB))/(REAL(INIL1,JPRB)-REAL(INIL2,JPRB))
  ZFACT(JLON)=0.5_JPRB+COS( RPI*ZZZ )/2.0_JPRB
ENDDO

CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,1,1,NDLON,NGPTOT,ZFACT,ZZFACT,'GP')

!        0.2 Diffusion coefficients for spectrum to minimize ripples
  
ZDIF(:)=1.0_JPRB
ZDIF(NSMAX  )=0.1_JPRB
ZDIF(NSMAX-1)=0.2_JPRB
ZDIF(NSMAX-2)=0.5_JPRB
ZDIF(NSMAX-3)=0.8_JPRB
ZDIF(NSMAX-4)=0.9_JPRB

!cf no diffusion for the time being
ZDIF=1.0_JPRB

!        0.3 Normalization for modal variances

ZMOVERN = REAL(NMSMAX,JPRB)/REAL(NSMAX,JPRB)
ZPI=2.0_JPRB*ASIN(1.0_JPRB)

DO JN=0,NSMAX
  IF (JN /= 0 .AND. JN /= NSMAX) THEN
    ZWEIGHT(JN)=2.0_JPRB*ZPI*JN*ZMOVERN
  ELSEIF (JN == 0) THEN
    ZWEIGHT(JN)=ZPI*ZMOVERN/4._JPRB
  ELSEIF (JN == NSMAX) THEN
    ZWEIGHT(JN)=ZPI*(REAL(NSMAX,JPRB)-0.25_JPRB)*ZMOVERN
  ENDIF
ENDDO

LCORCOSU_AUTO_TEST : IF (LCORCOSU_AUTO) THEN

!     Loop on variables :

  WRITE(NULOUT,*) ' Variables for Jb compact support (Auto-corr):'
  WRITE(NULOUT,*) '     1 : unbalanced temperature and surface pressure'
  WRITE(NULOUT,*) '     2 : vorticity'
  WRITE(NULOUT,*) '     3 : unbalanced divergence'
  WRITE(NULOUT,*) '     4 : specific humidity'
  IVARMAX=4
   IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3))THEN
    WRITE(NULOUT,*) '     5 : unbalanced ozone '
    CALL ABOR1(' SUEJBCOSU : No Ozone implemented in Aladin 3DVAR ')
    IVARMAX=5
  ENDIF

!        1. Auto-correlations compactly supported
!     -----------------------------------------------------------------

  VAR_LOOP : DO JFIL=1,IVARMAX

    IF (JFIL==1) THEN
      I_KDIM = KLEV + 1
    ELSE
      I_KDIM = KLEV
    ENDIF
    IF (KPRT>=1) WRITE(NULOUT,*) 'SUEJBCOSU - masking ',I_KDIM,'by',I_KDIM,&
     & 'matrix - JFIL=',JFIL,' d1,d2(km)=',ENIL1/1000._JPRB,ENIL2/1000._JPRB  

    ALLOCATE (ZCOV(I_KDIM,I_KDIM,0:KNUMB-1))
    ALLOCATE (ZMAT(I_KDIM,I_KDIM))
    ALLOCATE (ZVEC(I_KDIM,I_KDIM))
    ALLOCATE (ZVAL(I_KDIM))
    ALLOCATE (ZVALSQRT(I_KDIM))
    ZCOV(:,:,:)=0.0_JPRB
    IF (JFIL==1) ZCOV(:,:,:)=PCOVTPS(:,:,:)
    IF (JFIL==2) ZCOV(:,:,:)=PCOVP  (:,:,:)
    IF (JFIL==3) ZCOV(:,:,:)=PCOVD  (:,:,:)
    IF (JFIL==4) ZCOV(:,:,:)=PCOVQ  (:,:,:)

!         1.05. Convert Vorticity into Stream Function.

    IF ((JFIL==2).AND.(LSTREAM)) THEN
      WRITE(NULOUT,*) 'Warning: Streamfunction compactly supported instead of vorticity'
      DO JLEV1=1,I_KDIM
        DO JLEV2=1,I_KDIM
          DO JN = 1,KNUMB-1
            ZCOV(JLEV1,JLEV2,JN) = ZCOV(JLEV1,JLEV2,JN)&
             & * YRLEP%RLEPINN(YRLEP%NPNE(0)+JN)**2  
          ENDDO
          ZCOV(JLEV1,JLEV2,0) = ZCOV(JLEV1,JLEV2,1)*2.0_JPRB -&
           & ZCOV(JLEV1,JLEV2,2)*1.0_JPRB  
          IF (KPRT>=2) WRITE(NULOUT,*) 'Extrapolated value : ',ZCOV(JLEV1,JLEV2,0),&
           & 'Value 1 : ',ZCOV(JLEV1,JLEV2,1),&
           & 'Value 2 : ',ZCOV(JLEV1,JLEV2,2)  
        ENDDO
      ENDDO
    ENDIF

!         1.1.  Convert from power spectra to modal variances 
!               and calculate symmetric square root
      
    DO JN=0,NSMAX
      ZMAT(:,:)=ZCOV(:,:,JN) 
      IF (KPRT>=2) WRITE(NULOUT,*) 'SUEJBCOSU - eigenvalues matrix',JN
      CALL EIGENMD(ZMAT,ZVEC,ZVAL,I_KDIM,LLEVI,LLEVN,LLEVZ)
      IF (LLEVI) THEN
        WRITE(NULERR,*) ' SUEJBCOSU: ZMAT has at least one not real eigenvalue.'
        WRITE(NULERR,*) ' for total wavenumber =',JN
      ENDIF
      IF (LLEVN) THEN
        WRITE(NULERR,*) ' SUEJBCOSU: ZMAT has at least one real eigenvalue < 0.'
        WRITE(NULERR,*) ' for total wavenumber =',JN
      ENDIF
      IF (LLEVI.OR.LLEVN) CALL FLUSH(NULERR)
      DO JL=1,I_KDIM
        IF ((ZVAL(JL)<=0.0_JPRB).AND.(ABS(ZVAL(JL))>=1.E-20_JPRB))&
         & CALL ABOR1(' SUEJBCOSU : Suspicious big negative eigenvalue ')  
      ENDDO
      IF (LLEVI.OR.LLEVN) CALL ABOR1(' SUEJBCOSU: ABOR1 nr 1.1a')
      ZVALSQRT(:)=SQRT(ABS(ZVAL(:))/ZWEIGHT(JN))

      DO JJ=1,I_KDIM
        DO JK=1,I_KDIM
          ZCOV(JJ,JK,JN)=0.0_JPRB
          DO JL=1,I_KDIM
            ZCOV(JJ,JK,JN)=ZCOV(JJ,JK,JN)+ZVALSQRT(JL)*ZVEC(JJ,JL)*ZVEC(JK,JL)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    ALLOCATE (ZCORSP_3K(I_KDIM,0:KNUMB-1))
    ALLOCATE (ZZSPEC_3K(I_KDIM,NSPEC2))
    ALLOCATE (ZZGP_3K(NPROMA,I_KDIM,NGPBLKS))
    ALLOCATE (IVSETSC(I_KDIM))

!         1.15.  Set the B-level distribution of scalar fields for TAL

    IFLDPP=I_KDIM/NPRTRV
    IREST=I_KDIM-IFLDPP*NPRTRV
    DO JROCB=1,NPRTRV
      IF( JROCB <= IREST )THEN
        INUMLF(JROCB)=IFLDPP+1
      ELSE
        INUMLF(JROCB)=IFLDPP
      ENDIF
    ENDDO
    ILF = INUMLF(MYSETV)
    ISTG = 1
    DO JROCB=1,NPRTRV
      IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
      ISTG = ISTG+INUMLF(JROCB)
    ENDDO

!         1.2.  Make compact support for all pairs of levels

    LEV1_LOOP_10 : DO JLEV1=1,I_KDIM
      II=1
      ZCORSP_3K=0.0_JPRB
      LEV2_LOOP_11 : DO JLEV2=1,JLEV1

        IF (KPRT>=2) WRITE(NULOUT,*) 'SUEJBCOSU - jfil,jlev1,jlev2=',JFIL,JLEV1,JLEV2

!         1.2.1 Apply diffusion to spectrum of one pair of levels

        ZCORSP_3K(II,:)=ZDIF(:)*ZCOV(JLEV1,JLEV2,:)

        II=II+1
      ENDDO LEV2_LOOP_11

!         1.2.12 Force mean value for Vorticity and Divergence to 0.

      IF (((JFIL==2).AND.(.NOT.(LSTREAM))).OR.(JFIL==3)) ZCORSP_3K(:,0) = 0.0_JPRB

!         1.2.15 Fill a 2D spectral array from the 1D power spectrum

      CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,I_KDIM,0,NSMAX,NSPEC2,ZCORSP_3K,ZZSPEC_3K,'SP')

!         1.2.2  Convert into gridpoint structure with inverse bi-Fourier transform

      CALL EINV_TRANS(PSPSCALAR=ZZSPEC_3K,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=IVSETSC,&
       & PGP=ZZGP_3K)  

!         1.2.3  Mask the gridpoint structure

      DO JLEV=1,I_KDIM
        DO JROF=1,NGPTOT,NPROMA
          JBLK=(JROF-1)/NPROMA+1
          IEND=MIN(NPROMA,NGPTOT-JROF+1)
          DO II=1,IEND
            ZZGP_3K(II,JLEV,JBLK) = ZZGP_3K(II,JLEV,JBLK) * ZZFACT(JROF+II-1)
          ENDDO
        ENDDO
      ENDDO

!         1.2.35  Convert back to spectral repres. with direct bi-Fourier transform

      CALL EDIR_TRANS(PSPSCALAR=ZZSPEC_3K,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=IVSETSC,&
       & PGP=ZZGP_3K)  

!         1.2.4  Collect sqrt isotropically (now compactly supported) and send to other procs

! DM-local: we work with the row m=0 on proc 1 and send the result to the others

      IBFLEN=(NSMAX+1)*I_KDIM
      ITAG=MTAGFCE+5
      IF (MYSETW==NPROCM(0)) THEN
        ZCORSP_3K(:,:)=0.0_JPRB
        I3K=1
        LEV2_LOOP_12 : DO JLEV2=1,JLEV1
          II=1
          DO JN=0,NSMAX
! Note that each wave (m=0,n) contributes exactly one time and for the corresponding kstar only
            JM=0
            IKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
            ZCORSP_3K(I3K,IKSTAR)=ZCORSP_3K(I3K,IKSTAR)+ZZSPEC_3K(I3K,II)
            II=II+4
          ENDDO
          I3K=I3K+1
        ENDDO LEV2_LOOP_12
        ALLOCATE(ZBUFS(IBFLEN))
        ISHAPES(1)=I_KDIM*(NSMAX+1)
        ZBUFS(1:IBFLEN)=RESHAPE(ZCORSP_3K(:,:),ISHAPES)
        DO JROC=1,NPRTRW-1
          ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
          CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
          CALL MPL_SEND(ZBUFS,KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
           & CDSTRING='SUEJBCOSU:')  
        ENDDO
        DEALLOCATE(ZBUFS)
      ELSE
        ALLOCATE(ZBUFR(IBFLEN))
        CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
        CALL MPL_RECV(ZBUFR,KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
         & KOUNT=IMSGLEN,CDSTRING='SUEJBCOSU:')  
        IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUEJBCOSU : RECEIVED'//&
         & ' MESSAGE LENGTH OF WRONG SIZE')  
        ISHAPER(1)=I_KDIM
        ISHAPER(2)=NSMAX+1
        ZCORSP_3K(:,:)=RESHAPE(ZBUFR(1:IBFLEN),ISHAPER)
        DEALLOCATE(ZBUFR)
      ENDIF

      I3K=1
      LEV2_LOOP_14 : DO JLEV2=1,JLEV1
        ZCOV(JLEV1,JLEV2,:)=ZCORSP_3K(I3K,:)
        I3K=I3K+1
      ENDDO LEV2_LOOP_14

    ENDDO LEV1_LOOP_10

    DEALLOCATE (ZCORSP_3K,ZZSPEC_3K,ZZGP_3K,IVSETSC)

!         1.3.  Update symmetric square root upper diagonal

    DO JJ=1,I_KDIM
      DO JK=JJ+1,I_KDIM
        ZCOV(JJ,JK,:)=ZCOV(JK,JJ,:)
      ENDDO
    ENDDO

!         1.4.  Go back to covariances, squaring symmetric sqrt

    IF (JFIL==1) THEN 
      PCOVTPS(:,:,:)=0.0_JPRB
      DO JN=0,NSMAX
        DO JJ=1,I_KDIM
          DO JK=1,I_KDIM
            DO JL=1,I_KDIM
              PCOVTPS(JJ,JK,JN)=PCOVTPS(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)*ZWEIGHT(JN)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ELSEIF (JFIL==2) THEN
      PCOVP(:,:,:)=0.0_JPRB
      DO JN=0,NSMAX
        DO JJ=1,I_KDIM
          DO JK=1,I_KDIM
            DO JL=1,I_KDIM
              PCOVP(JJ,JK,JN)=PCOVP(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)*ZWEIGHT(JN)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
!   Convert Compactly Supported Stream Function into modified vorticity
      IF (LSTREAM) THEN
        DO JJ=1,I_KDIM
          DO JK=1,I_KDIM
            DO JN = 1,KNUMB-1
              PCOVP(JJ,JK,JN) = PCOVP(JJ,JK,JN)&
               & * YRLEP%RLEPDIN(YRLEP%NPNE(0)+JN)**2  
            ENDDO
          ENDDO
        ENDDO
      ENDIF
    ELSEIF (JFIL==3) THEN
      PCOVD(:,:,:)=0.0_JPRB
      DO JN=0,NSMAX
        DO JJ=1,I_KDIM
          DO JK=1,I_KDIM
            DO JL=1,I_KDIM
              PCOVD(JJ,JK,JN)=PCOVD(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)*ZWEIGHT(JN)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ELSEIF (JFIL==4) THEN
      PCOVQ(:,:,:)=0.0_JPRB
      DO JN=0,NSMAX
        DO JJ=1,I_KDIM
          DO JK=1,I_KDIM
            DO JL=1,I_KDIM
              PCOVQ(JJ,JK,JN)=PCOVQ(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)*ZWEIGHT(JN)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDIF

    DEALLOCATE (ZCOV,ZMAT,ZVEC,ZVAL,ZVALSQRT)

  ENDDO VAR_LOOP

ENDIF LCORCOSU_AUTO_TEST

LCORCOSU_STAT_TEST : IF (LCORCOSU_STAT) THEN

!        2. Vertical cross-covariances compactly supported
!     -----------------------------------------------------------------

!     Loop on variables :

  WRITE(NULOUT,*) ' Variables for Jb compact support (Vert cross-cov):'
  WRITE(NULOUT,*) '     1 : unbalanced temperature and surface pressure'
  WRITE(NULOUT,*) '     2 : unbalanced divergence'
  WRITE(NULOUT,*) '     3 : specific humidity'
  IVARMAX=3
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3))THEN
    WRITE(NULOUT,*) '     4 : unbalanced ozone '
    CALL ABOR1(' SUEJBCOSU : No Ozone implemented in Aladin 3DVAR ')
    IVARMAX=4
  ENDIF

  VAR_LOOP_2 : DO JFIL=1,IVARMAX

    IF (JFIL==1) THEN
      I_KDIM1 = KLEV + 1
      I_KDIM2 = 2 * KLEV
    ELSEIF (JFIL==2) THEN
      I_KDIM1 = KLEV
      I_KDIM2 = KLEV
    ELSEIF (JFIL==3) THEN
      I_KDIM1 = KLEV
      I_KDIM2 = 3 * KLEV + 1
    ENDIF
    I_KDIM_3K = I_KDIM2
    IF (KPRT>=1) WRITE(NULOUT,*) 'SUEJBCOSU - masking ',I_KDIM,'by',I_KDIM,&
     & 'matrix - JFIL=',JFIL,' d1,d2(km)=',ENIL1/1000._JPRB,ENIL2/1000._JPRB  

    ALLOCATE (ZCORSP_3K(I_KDIM_3K,0:KNUMB-1))
    ALLOCATE (ZZSPEC_3K(I_KDIM_3K,NSPEC2))
    ALLOCATE (ZZGP_3K(NPROMA,I_KDIM_3K,NGPBLKS))
    ALLOCATE (IVSETSC(I_KDIM_3K))

!         2.15.  Set the B-level distribution of scalar fields for TAL

    IFLDPP=I_KDIM_3K/NPRTRV
    IREST=I_KDIM_3K-IFLDPP*NPRTRV
    DO JROCB=1,NPRTRV
      IF( JROCB <= IREST )THEN
        INUMLF(JROCB)=IFLDPP+1
      ELSE
        INUMLF(JROCB)=IFLDPP
      ENDIF
    ENDDO
    ILF = INUMLF(MYSETV)
    ISTG = 1
    DO JROCB=1,NPRTRV
      IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
      ISTG = ISTG+INUMLF(JROCB)
    ENDDO

!         2.2.  Make compact support for all pairs of levels

    LEV1_LOOP_20 : DO JLEV1=1,I_KDIM1
      II=1
      LEV2_LOOP_21 : DO JLEV2=1,I_KDIM2

        IF (KPRT>=2) WRITE(NULOUT,*) 'SUEJBCOSU - jfil,jlev1,jlev2=',JFIL,JLEV1,JLEV2

!         2.2.1 Apply diffusion to spectrum of one pair of levels

        IF (JFIL==1) ZCORSP_3K(II,:)=ZDIF(:)*JB_STRUCT%JB_DATA%STPS(JLEV1,JLEV2,:)
        IF (JFIL==2) ZCORSP_3K(II,:)=ZDIF(:)*JB_STRUCT%JB_DATA%SDIV(JLEV1,JLEV2,:)
        IF (JFIL==3) ZCORSP_3K(II,:)=ZDIF(:)*JB_STRUCT%JB_DATA%SHUM(JLEV1,JLEV2,:)

        II=II+1
      ENDDO LEV2_LOOP_21

!         2.2.15 Fill a 2D spectral array from the 1D spectrum

      CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,I_KDIM_3K,0,NSMAX,NSPEC2,ZCORSP_3K,ZZSPEC_3K,'SP')

!         2.2.2  Convert into gridpoint structure with inverse bi-Fourier transform

      CALL EINV_TRANS(PSPSCALAR=ZZSPEC_3K,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=IVSETSC,&
       & PGP=ZZGP_3K)  

!         2.2.3  Mask the gridpoint structure

      DO JLEV=1,I_KDIM_3K
        DO JROF=1,NGPTOT,NPROMA
          JBLK=(JROF-1)/NPROMA+1
          IEND=MIN(NPROMA,NGPTOT-JROF+1)
          DO II=1,IEND
            ZZGP_3K(II,JLEV,JBLK) = ZZGP_3K(II,JLEV,JBLK) * ZZFACT(JROF+II-1)
          ENDDO
        ENDDO
      ENDDO

!         2.2.35  Convert back to spectral repres. with direct bi-Fourier transform

      CALL EDIR_TRANS(PSPSCALAR=ZZSPEC_3K,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=IVSETSC,&
       & PGP=ZZGP_3K)  

!         2.2.4  Collect isotropically (now compactly supported) and send to other procs

! DM-local: we work with the row m=0 on proc 1 and send the result to the others

      IBFLEN=(NSMAX+1)*I_KDIM_3K
      ITAG=MTAGFCE+6
      IF (MYSETW==NPROCM(0)) THEN
        ZCORSP_3K(:,:)=0.0_JPRB
        I3K=1
        LEV2_LOOP_22 : DO JLEV2=1,I_KDIM2
          II=1
          DO JN=0,NSMAX
! Note that each wave (m=0,n) contributes exactly one time and for the corresponding kstar only
            JM=0
            IKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
            ZCORSP_3K(I3K,IKSTAR)=ZCORSP_3K(I3K,IKSTAR)+ZZSPEC_3K(I3K,II)
            II=II+4
          ENDDO
          I3K=I3K+1
        ENDDO LEV2_LOOP_22
        ALLOCATE(ZBUFS(IBFLEN))
        ISHAPES(1)=I_KDIM_3K*(NSMAX+1)
        ZBUFS(1:IBFLEN)=RESHAPE(ZCORSP_3K(:,:),ISHAPES)
        DO JROC=1,NPRTRW-1
          ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
          CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
          CALL MPL_SEND(ZBUFS,KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
           & CDSTRING='SUEJBCOSU:')  
        ENDDO
        DEALLOCATE(ZBUFS)
      ELSE
        ALLOCATE(ZBUFR(IBFLEN))
        CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
        CALL MPL_RECV(ZBUFR,KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
         & KOUNT=IMSGLEN,CDSTRING='SUEJBCOSU:')  
        IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUEJBCOSU : RECEIVED'//&
         & ' MESSAGE LENGTH OF WRONG SIZE')  
        ISHAPER(1)=I_KDIM_3K
        ISHAPER(2)=NSMAX+1
        ZCORSP_3K(:,:)=RESHAPE(ZBUFR(1:IBFLEN),ISHAPER)
        DEALLOCATE(ZBUFR)
      ENDIF

!         2.4.  Go back to covariances

      I3K=1
      LEV2_LOOP_24 : DO JLEV2=1,I_KDIM2
        IF (JFIL==1) JB_STRUCT%JB_DATA%STPS(JLEV1,JLEV2,:)=ZCORSP_3K(I3K,:)
        IF (JFIL==2) JB_STRUCT%JB_DATA%SDIV(JLEV1,JLEV2,:)=ZCORSP_3K(I3K,:)
        IF (JFIL==3) JB_STRUCT%JB_DATA%SHUM(JLEV1,JLEV2,:)=ZCORSP_3K(I3K,:)
        I3K=I3K+1
      ENDDO LEV2_LOOP_24

    ENDDO LEV1_LOOP_20

    DEALLOCATE (ZCORSP_3K,ZZSPEC_3K,ZZGP_3K,IVSETSC)

  ENDDO VAR_LOOP_2

ENDIF LCORCOSU_STAT_TEST

LCORCOSU_HBAL_TEST : IF (LCORCOSU_HBAL) THEN

!        3. Horizontal balance compactly supported
!     -----------------------------------------------------------------

!        3.1 Masking coefficients for grid point structure
!            Specific masking for horizontal balance

  INIL1=NDLUNG+ENILHBAL1/ZDEL
  INIL2=NDLUNG+ENILHBAL2/ZDEL

  IF ((INIL1<NDLUNG).OR.(INIL2<NDLUNG).OR.(INIL1>IDUNX).OR.(INIL2>IDUNX)&
   & .OR.(INIL1>=INIL2)) CALL ABOR1(' SUEJBCOSU : ILLEGAL ENILHBAL1 OR ENILHBAL2')  
  ZFACT(:)=0.0_JPRB
  DO JLON=1,INIL1
    ZFACT(JLON)=1.0_JPRB
  ENDDO
  DO JLON=INIL1+1,INIL2
    ZZZ=(REAL(INIL1,JPRB)-REAL(JLON,JPRB))/(REAL(INIL1,JPRB)-REAL(INIL2,JPRB))
    ZFACT(JLON)=0.5_JPRB+COS( RPI*ZZZ )/2.0_JPRB
  ENDDO

  CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,1,1,NDLON,NGPTOT,ZFACT,ZZFACT,'GP')

!     Loop on variables :

  WRITE(NULOUT,*) ' Variables for Jb compact support (Horiz bal):'
  WRITE(NULOUT,*) '     1 : just one - the statistical geostrophic operator'

! proc 1 has the full spectrum from 0 to NSMAX locally, so he sends to the others

  IBFLEN=NSMAX+1
  ITAG=MTAGFCE+7
  IF (MYSETW==NPROCM(0)) THEN
    ZCORSP(:)=0.0_JPRB
    II=1
    DO JN=0,NSMAX
! Note that each wave (m=0,n) contributes exactly one time and for the corresponding kstar only
      JM=0
      IKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
      ZCORSP(IKSTAR)=ZCORSP(IKSTAR)+ZDIF(JN)*JB_STRUCT%JB_DATA%BFACT(II)
      II=II+4
    ENDDO
    DO JROC=1,NPRTRW-1
      ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
      CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
      CALL MPL_SEND(ZCORSP(:),KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
       & CDSTRING='SUEJBCOSU:')  
    ENDDO
  ELSE
    CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
    CALL MPL_RECV(ZCORSP(:),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
     & KOUNT=IMSGLEN,CDSTRING='SUEJBCOSU:')  
    IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUEJBCOSU : RECEIVED'//&
     & ' MESSAGE LENGTH OF WRONG SIZE')  
  ENDIF

!         3.2.15 Fill a 2D spectral array from the 1D spectrum

  CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,1,0,NSMAX,NSPEC2,ZCORSP,ZZSPEC,'SP')

!         3.2.2  Convert into gridpoint structure with inverse bi-Fourier transform

  CALL ESPEREE(YDGEOMETRY,1,1,ZZSPEC,ZZGP)

!         3.2.3  Mask the gridpoint structure

  ZZGP(:)=ZZGP(:)*ZZFACT(:)

!         3.2.35  Convert back to spectral repres. with direct bi-Fourier transform

  CALL EREESPE(YDGEOMETRY,1,1,ZZSPEC,ZZGP)

!         3.2.4  Collect isotropically (now compactly supported) and send to other procs

! DM-local: we work with the row m=0 on proc 1 and send the result to the others

  IBFLEN=NSMAX+1
  ITAG=MTAGFCE+8
  IF (MYSETW==NPROCM(0)) THEN
    ZCORSP(:)=0.0_JPRB
    II=1
    DO JN=0,NSMAX
! Note that each wave (m=0,n) contributes exactly one time and for the corresponding kstar only
      JM=0
      IKSTAR=FKSTAR(JN,JM,NSMAX,NMSMAX)
      ZCORSP(IKSTAR)=ZCORSP(IKSTAR)+ZZSPEC(II)
      II=II+4
    ENDDO
    DO JROC=1,NPRTRW-1
      ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
      CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
      CALL MPL_SEND(ZCORSP(:),KDEST=NPRCIDS(ISEND),KTAG=ITAG,&
       & CDSTRING='SUEJBCOSU:')  
    ENDDO
  ELSE
    CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
    CALL MPL_RECV(ZCORSP(:),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG,&
     & KOUNT=IMSGLEN,CDSTRING='SUEJBCOSU:')  
    IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUEJBCOSU : RECEIVED'//&
     & ' MESSAGE LENGTH OF WRONG SIZE')  
  ENDIF

!         3.4.  Go back to Inverse Laplacian on the torus

  CALL EFILL_ISOTROPIC(YDGEOMETRY,YRLAP%NVALUE,YRLEP%MVALUE,1,0,NSMAX,NSPEC2,ZCORSP,JB_STRUCT%JB_DATA%BFACT,'SF')

ENDIF LCORCOSU_HBAL_TEST

!     -----------------------------------------------------------------

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SUEJBCOSU',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBCOSU

