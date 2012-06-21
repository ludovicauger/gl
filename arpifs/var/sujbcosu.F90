SUBROUTINE SUJBCOSU (KPRT,PCOVTPS,PCOVP,PCOVD,PCOVQ,PCOVO3,&
                     &KLEV,KNUMB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG     ,NDGNH    ,NSMAX    ,NTMAX
USE YOMCT0   , ONLY : NPRTRW
USE YOMLEG   , ONLY : RW       ,RMU
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI      ,RA
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,NPROCM   ,&
            &MYSETV
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE
USE YOM_YGFL , ONLY : YO3

#ifdef DOC
!**** *SUJBCOSU* - Enforce compactly supported correlations

!     Purpose. Smooth out ghost increments and spectral sampling noise.
!     --------

!     ----------
!     Interface. CALL SUJBCOSU(...)
!     ----------

!     Explicit arguments : In     : KPRT     = print level
!     -------------------- In/out : PCOVx    = covariances for parameter x
!                          In     : KLEV     = number of levels in PCOVx
!                          In     : KNUMB    = number of spectral matrices in PCOVx

!     Method.
!     -------
!        Use the Legendre transforms to go between power spectra of 
!     horizontal correlations and polar isotropic covariance structures.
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
!
!     The above only applies for compact support level by level. To extend
!     the code to the whole covariance matrix, compact support is needed for 
!     the correlation between all pairs of levels. In other words, instead
!     of applying compact support to the diagonal of the covariance matrices only,
!     apply it to the whole matrix. The approach is to form the symmetric square
!     root of the covariance matrix, then apply the compact support to all
!     pairs of levels of the symmetric square root following the approach above, 
!     and then come back to the covariance matrix. Manipulating the symmetric
!     square root only guarantees positive definite covariance matrices.
!
!     Due to the symmetry, only the diagonal elements and below need to be
!     calculated explicitly, reducing the calculations by a factor of two.
!     
!     

!     Reference. Gaspari & Cohn 1996 (Math Geology), Courtier & al part I 1997
!     ---------  plus some experimentation at AES (P. Gauthier 1996)


!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-02-06 F.Bouttier : write original
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREE'.
!     01-04-02 E. Holm    : Extend code to 3D compact support. Call moved
!                           from SUJBCOR to SUJBDAT.
!     01-11-08 E.Holm     : Fix for compact support
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KNUMB

!        Arguments
INTEGER_M, INTENT(IN) :: KPRT
REAL_B, INTENT(INOUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),&
    &PCOVQ (KLEV,KLEV,0:KNUMB-1),&
    &PCOVO3(KLEV,KLEV,0:KNUMB-1),&
    &PCOVP(KLEV,KLEV,0:KNUMB-1),&
    &PCOVD(KLEV,KLEV,0:KNUMB-1)

REAL_B :: ZPNM0(NDGNH,2*NTMAX)
REAL_B :: ZCORSP(0:NSMAX),ZCORGP(NDGLG),ZDIF(0:NSMAX)

REAL_B, ALLOCATABLE :: ZCOV(:,:,:), ZMAT(:,:), ZVEC(:,:), ZVAL(:), ZVALSQRT(:)
  

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOF, JGL, JFIL, JLEV1, JLEV2, JJ, JK, JL, JN, IVARMAX, KDIM
INTEGER_M :: JROC,ISENDSETA,IBFLEN,IMSGLEN,IRECV,ISEND,ITAG
!     LOCAL REAL SCALARS
REAL_B :: ZASY, ZD1, ZD2, ZFACT(NDGLG), ZMU1, ZMU2, ZSYM

!    INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET

INTERFACE
#include "trans_inq.h"
END INTERFACE

!     -----------------------------------------------------------------
!     Note the links with the notations of Courtier et al 97, part I :
!         zspec is the power spectrum = (2n+1)bn
!         bn = zspec/(2n+1) is the modal spectrum
!         fn = sqrt(2n+1)bn = zspec/sqrt(2n+1) is the representation
!                      with speree(fn)=gridpoint structure
!         fgscnm=sqrt( (2n+1)/zspec ) is the inverse square root
!         hn = sqrt(sqrt(2n+1)fn) = sqrt(zspec) is the repr of the convol sqrt
!         hn * hn = sqrt(2n+1)fn = zspec
!     here we want to mask speree(hn), rebuild zspec = hn^2 then fgscnm
!     -----------------------------------------------------------------
!        0. Initializations

!        0.1 Masking coefficients for grid point structure
ZD1=4000._JPRB
ZD2=ZD1*1.5_JPRB
IF ((ZD1<_ZERO_).OR.(ZD2>20000._JPRB).OR.(ZD2<_ZERO_).OR.(ZD2>20000._JPRB)&
    &.OR.(ZD1>ZD2)) CALL ABOR1(' SUJBCOSU : ILLEGAL ZD1 OR ZD2')
IF(NDGNH/=NDGLG/2)CALL ABOR1(' SUJBCOSU : ODD NDGLG IS NOT SUPPORTED')
ZMU1=COS(ZD1*1000._JPRB/RA)
ZMU2=COS(ZD2*1000._JPRB/RA)
DO JGL=1,NDGLG
  IF     (RMU(JGL)>ZMU1) THEN
    ZFACT(JGL)=1._JPRB
  ELSEIF (RMU(JGL)<ZMU2) THEN
    ZFACT(JGL)=0
  ELSE
    ZFACT(JGL)=_HALF_+COS( RPI*(ZMU1-RMU(JGL))/(ZMU1-ZMU2) )/_TWO_
  ENDIF
ENDDO

!        0.2 Diffusion coefficients for spectrum to minimize ripples
  
  ZDIF(:)=_ONE_
  ZDIF(NSMAX  )=0.1_JPRB
  ZDIF(NSMAX-1)=0.2_JPRB
  ZDIF(NSMAX-2)=0.5_JPRB
  ZDIF(NSMAX-3)=0.8_JPRB
  ZDIF(NSMAX-4)=0.9_JPRB

!        0.3 Prepare the Legendre polynomials

IBFLEN=NDGNH*(2*NTMAX)
ITAG=MTAGFCE+4
IF (MYSETW==NPROCM(0)) THEN
  ZPNM0(:,:)=_ZERO_
  CALL TRANS_INQ(PRPNM=ZPNM0(1:NDGNH,1:2*NTMAX))
  DO JROC=1,NPRTRW-1
    ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
    CALL MPL_SEND(ZPNM0(:,:),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
           &   CDSTRING='SUJBCOR:')
  ENDDO
ELSE
  CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
  CALL MPL_RECV(ZPNM0(:,:),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='SUJBCOR:')
  IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUJBCOR : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF


!     Loop on variables :

WRITE(NULOUT,*) ' Variables for Jb compact support :'
WRITE(NULOUT,*) '     1 : unbalanced temperature and surface pressure'
WRITE(NULOUT,*) '     2 : vorticity'
WRITE(NULOUT,*) '     3 : unbalanced divergence'
WRITE(NULOUT,*) '     4 : specific humidity'
IVARMAX=4
IF(YO3%LSP)THEN
  WRITE(NULOUT,*) '     5 : unbalanced ozone '
  IVARMAX=5
ENDIF

! Only humidity and ozone
VAR_LOOP : DO JFIL=4,IVARMAX

  IF (JFIL==1) THEN
    KDIM = KLEV + 1
  ELSE
    KDIM = KLEV
  ENDIF
  IF (KPRT>=1) WRITE(NULOUT,*) 'SUJBCOSU - masking ',KDIM,'by',KDIM,&
      &'matrix - JFIL=',JFIL,' d1,d2(km)=',INT(ZD1),INT(ZD2)

  ALLOCATE (ZCOV(KDIM,KDIM,0:KNUMB-1))
  ALLOCATE (ZMAT(KDIM,KDIM))
  ALLOCATE (ZVEC(KDIM,KDIM))
  ALLOCATE (ZVAL(KDIM))
  ALLOCATE (ZVALSQRT(KDIM))
  ZCOV(:,:,:)=_ZERO_
  IF (JFIL==1) ZCOV(:,:,:)=PCOVTPS(:,:,:)
  IF (JFIL==2) ZCOV(:,:,:)=PCOVP  (:,:,:)
  IF (JFIL==3) ZCOV(:,:,:)=PCOVD  (:,:,:)
  IF (JFIL==4) ZCOV(:,:,:)=PCOVQ  (:,:,:)
  IF (JFIL==5) ZCOV(:,:,:)=PCOVO3 (:,:,:)

!           1.  Calculate symmetric square root
      
  DO JN=0,NSMAX
    ZMAT(:,:)=ZCOV(:,:,JN) 
    IF (KPRT>=2) WRITE(NULOUT,*) 'SUJBCOSU - eigenvalues matrix',JN
    CALL EIGENMD(ZMAT,ZVEC,ZVAL,KDIM)
    ZVALSQRT(:)=SQRT(ZVAL(:))
    DO JJ=1,KDIM
      DO JK=1,KDIM
        ZCOV(JJ,JK,JN)=_ZERO_
        DO JL=1,KDIM
          ZCOV(JJ,JK,JN)=ZCOV(JJ,JK,JN)+ZVALSQRT(JL)*ZVEC(JJ,JL)*ZVEC(JK,JL)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

!           2.  Make compact support for all pairs of levels

  LEV1_LOOP : DO JLEV1=1,KDIM
    LEV2_LOOP : DO JLEV2=1,JLEV1

      IF (KPRT>=2) WRITE(NULOUT,*) 'SUJBCOSU - jfil,jlev1,jlev2=',JFIL,JLEV1,JLEV2

!           2.1 Apply diffusion to spectrum of one pair of levels

      ZCORSP(:)=ZDIF(:)*ZCOV(JLEV1,JLEV2,:)

!           2.2  Convert into gridpoint structure with inverse Legendre transform

      IOF=NTMAX+2
      DO JGL=1,NDGNH
        ZSYM=0._JPRB
        ZASY=0._JPRB
        DO JN=0,NSMAX,2
          ZSYM=ZSYM+ZPNM0(JGL,IOF-JN)*ZCORSP(JN)
        ENDDO
        DO JN=1,NSMAX,2
          ZASY=ZASY+ZPNM0(JGL,IOF-JN)*ZCORSP(JN)
        ENDDO
        ZCORGP(JGL)=ZSYM+ZASY
        ZCORGP(NDGLG+1-JGL)=ZSYM-ZASY
      ENDDO

!          2.3  Mask the gridpoint structure

      ZCORGP(:)=ZCORGP(:)*ZFACT(:)

!          2.4  Convert back to spectral repres. with direct Legendre transform

      IOF=NTMAX+2
      ZCORSP(:)=_ZERO_
      DO JGL=1,NDGLG/2
        ZSYM=ZCORGP(JGL)+ZCORGP(NDGLG+1-JGL)
        ZASY=ZCORGP(JGL)-ZCORGP(NDGLG+1-JGL)
        DO JN=0,NSMAX,2
          ZCORSP(JN)=ZCORSP(JN)+RW(JGL)*ZPNM0(JGL,IOF-JN)*ZSYM
        ENDDO
        DO JN=1,NSMAX,2
          ZCORSP(JN)=ZCORSP(JN)+RW(JGL)*ZPNM0(JGL,IOF-JN)*ZASY
        ENDDO
      ENDDO

!          2.4  Update symmetric square root (now compactly supported)

      ZCOV(JLEV1,JLEV2,:)=ZCORSP(:)

    ENDDO LEV2_LOOP
  ENDDO LEV1_LOOP

!          3.  Update symmetric square root upper diagonal

  DO JJ=1,KDIM
    DO JK=JJ+1,KDIM
      ZCOV(JJ,JK,:)=ZCOV(JK,JJ,:)
    ENDDO
  ENDDO

!           4.  Go back to covariances, squaring symmetric sqrt

  IF (JFIL==1) THEN 
    PCOVTPS(:,:,:)=_ZERO_
    DO JN=0,NSMAX
      DO JJ=1,KDIM
        DO JK=1,KDIM
          DO JL=1,KDIM
             PCOVTPS(JJ,JK,JN)=PCOVTPS(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ELSEIF (JFIL==2) THEN
    PCOVP(:,:,:)=_ZERO_
    DO JN=0,NSMAX
      DO JJ=1,KDIM
        DO JK=1,KDIM
          DO JL=1,KDIM
             PCOVP(JJ,JK,JN)=PCOVP(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ELSEIF (JFIL==3) THEN
    PCOVD(:,:,:)=_ZERO_
    DO JN=0,NSMAX
      DO JJ=1,KDIM
        DO JK=1,KDIM
          DO JL=1,KDIM
             PCOVD(JJ,JK,JN)=PCOVD(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ELSEIF (JFIL==4) THEN
    PCOVQ(:,:,:)=_ZERO_
    DO JN=0,NSMAX
      DO JJ=1,KDIM
        DO JK=1,KDIM
          DO JL=1,KDIM
             PCOVQ(JJ,JK,JN)=PCOVQ(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ELSEIF (JFIL==5) THEN
    PCOVO3(:,:,:)=_ZERO_
    DO JN=0,NSMAX
      DO JJ=1,KDIM
        DO JK=1,KDIM
          DO JL=1,KDIM
             PCOVO3(JJ,JK,JN)=PCOVO3(JJ,JK,JN)+ZCOV(JJ,JL,JN)*ZCOV(JK,JL,JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE (ZCOV,ZMAT,ZVEC,ZVAL,ZVALSQRT)

ENDDO VAR_LOOP

RETURN
END SUBROUTINE SUJBCOSU

