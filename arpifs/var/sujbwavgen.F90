SUBROUTINE SUJBWAVGEN

!      SUJBWAVGEN - Generate Covariance matrices for wavelet Jb

!     Purpose: Generate statistics for wavelet Jb
!     -------

!     Interface: called from SUJBWAVELET
!     ---------

!     Author: Mike Fisher 98-06-23
!     ------

!     Modifications:
!     -------------
!       M.Hamrud   : 00-02-02  Removal of MYSENDA etc.

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN,     ONLY : NULOUT
USE YOMLAP,     ONLY : NASM0    ,MYMS     ,NSPINDXG ,NVALUE
USE YOMDIMO  , ONLY : NOBTOVG
USE YOMDIM,     ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2,&
                       &LSPO3    ,NSPEC2G  ,NFLEVG   ,NS3D,&
                       &NS2D     ,NUMP     ,NTMAX    ,NDGNH
USE YOMSP,      ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV,&
                       &SPT      ,SPQ      ,SPO3     ,SPSP
USE YOMJG,      ONLY : BFACT1   ,BFACT2   ,FGSCNM   ,LCORCOSU
USE YOMCVA,     ONLY : NVA3D    ,NVA2D    ,NVATOVV
USE YOMMP,      ONLY : MYLEVS   ,MYSETW   ,NPROCM   ,NPRCIDS, MYSETV
USE YOMCT0,     ONLY : NPROC    ,LMESSP   ,NPRTRW
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMPI   , ONLY : MREALT
USE YOMLEG   , ONLY : RPNM
USE YOMVAR   , ONLY : LTOVSCV
USE YOMWAVELET, ONLY : CINFCDF  ,N_FCDIFFS, N_WAVELET_SCALES,&
                       &VCORVO, VCORD, VCORTPS, VCORQ, VCORO3,&
                       &MSCALE, LJBWFDMEM, WAVELET_VCOR_STRUCT,&
                       &WAVELET_FILTERS


IMPLICIT NONE


INTEGER_M ::      j, jfie, jlev, inm, jn, jm, jscale, ifl, ierr, inf3d,&
             &ibflen, itag, jroc, isend, imsglen, itagr, isendr,irecv
INTEGER_M :: ISENDSETA
REAL_B ::         zndiffs, zpole, zfilt
REAL_B ::         zzp(NFLSUR,NSPEC2),zgspa3(NFLEVG,NSPEC2G,NS3D),&
             &zgspa2(NSPEC2G,NS2D),ZSPA3(NFLSUR,NSPEC2,NS3D),&
             &ZSPA2(NSPEC2,NS2D),ZSPAVG3(NFLSUR,NSPEC2,NS3D),&
             &ZSPAVG2(NSPEC2,NS2D),ZFGSCNM(1+5*NFLEVG,0:NSMAX),&
             &ZPNM0(NDGNH,2*NTMAX)
REAL_B, ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:),ztovscvx(:,:)
CHARACTER*16 clfile

!    INTEGER FUNCTIONS
INTEGER_M :: MYSENDSET,MYRECVSET

INTERFACE
#include "readvec.h"
#include "jghcor.h"
END INTERFACE

9990 FORMAT (' ALLOCATED MEMORY FOR FORECAST DIFFERENCES',8(1X,I8))

!       Allocate memory to store the vectors to save on I/O

IF (LJBWFDMEM) THEN
  ALLOCATE (ZSP3MEM(NFLSUR,NSPEC2,NS3D,N_FCDIFFS))
  WRITE (NULOUT,9990) SIZE(ZSP3MEM),SHAPE(ZSP3MEM)

  ALLOCATE (ZSP2MEM(NSPEC2,NS2D,N_FCDIFFS))
  WRITE (NULOUT,9990) SIZE(ZSP2MEM),SHAPE(ZSP2MEM)
ENDIF

!       Calculate the mean forecast difference

WRITE (NULOUT,*) 'Calculate mean forecast difference'

SPA3(:,:,:)    = _ZERO_
SPA2(:,:)      = _ZERO_
ZSPAVG3(:,:,:) = _ZERO_
ZSPAVG2  (:,:) = _ZERO_

DO j=1,N_FCDIFFS
  clfile = CINFCDF
  WRITE (clfile(7:9),'(I3.3)') j
  CALL READVEC  (clfile)
  IF (LJBWFDMEM) THEN
    ZSP3MEM(:,:,:,j) = SPA3(:,:,:)
    ZSP2MEM(:,:,j)   = SPA2(:,:)
  ENDIF

  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

  ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:) + (SPA3(:,:,:)-ZSPAVG3(:,:,:))/REAL(j,JPRB)
  ZSPAVG2  (:,:) = ZSPAVG2  (:,:) + (SPA2  (:,:)-ZSPAVG2  (:,:))/REAL(j,JPRB)
ENDDO

!       Calculate the sample standard deviations in grid space

WRITE (NULOUT,*) 'Calculate Sample Gridpoint Standard Deviations'

CALL SCALEFE (_ZERO_)

!       First, put -N_FCDIFFS times the square of the mean into FCEBUF

SPA3(:,:,:) = ZSPAVG3(:,:,:)
SPA2  (:,:) = ZSPAVG2  (:,:)
CALL STEPO    ('0AA00S000')

zndiffs = REAL(-N_FCDIFFS,JPRB)
CALL SCALEFE (zndiffs)

!       Next, add in the squares of the gridpoint values

DO j=1,N_FCDIFFS
  IF (LJBWFDMEM) THEN
    SPA3(:,:,:) = ZSP3MEM(:,:,:,j)
    SPA2(:,:)   = ZSP2MEM(:,:,j)
  ELSE
    clfile = CINFCDF
    WRITE (clfile(7:9),'(I3.3)') j
    CALL READVEC  (clfile)
  ENDIF
  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)
  CALL STEPO    ('0AA00S000')
ENDDO

!       Finally, scale by 1/N_FCDIFFS and take the square root

zndiffs=_ONE_/N_FCDIFFS
CALL SCALEFE (zndiffs)
CALL SQRTFE

!       Filter FCEBUF to remove sampling noise.

CALL FLTFCERR

!       Calculate the horizontal correlations

WRITE (NULOUT,*) 'Calculate Horizontal Correlations'

ZFGSCNM(:,:) = _ZERO_

DO j=1,N_FCDIFFS
  IF (LJBWFDMEM) THEN
    SPA3(:,:,:) = ZSP3MEM(:,:,:,j)
    SPA2(:,:)   = ZSP2MEM(:,:,j)
  ELSE
    clfile = CINFCDF
    WRITE (clfile(7:9),'(I3.3)') j
    CALL READVEC  (clfile)
  ENDIF

  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

  SPA3(:,:,:)    = SPA3(:,:,:) - ZSPAVG3(:,:,:)
  SPA2(:,:)      = SPA2(:,:)   - ZSPAVG2  (:,:)

  CALL STEPO('0AA00GAG0')

  IF(LTOVSCV) THEN
    ALLOCATE(ztovscvx(NOBTOVG,NVATOVV))
  ELSE
    ALLOCATE(ztovscvx(0,0))
  ENDIF

  IF (NPROC > 1) THEN
    CALL GATHERSPA (zgspa3,zgspa2,ztovscvx)
  ELSE
    zgspa3(:,:,:) = SPA3(:,:,:)
    zgspa2(:,:)   = SPA2(:,:)
  ENDIF

  inf3d=0
  DO jfie=1,NS3D
    IF (NVA3D(jfie) == 1) THEN
      inf3d=inf3d+1
      DO jlev=1,NFLEVG
        ifl=jlev+(inf3d-1)*NFLEVG
        inm=0
        DO jn=0,NSMAX
          DO jm=-jn,jn
            inm=inm+1
            ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
             &+ (_ONE_+REAL(MIN(1,ABS(jm)),JPRB) )&
             &*(ZGSPA3(jlev,NSPINDXG(inm),jfie)**2)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF (inf3d > 5) CALL ABOR1 ('sujbwavgen inf3d>5')

  DO jfie=1,NS2D
    IF (NVA2D(jfie) == 1) THEN
      ifl=1 + inf3d*NFLEVG
      inm=0
      DO jn=0,NSMAX
        DO jm=-jn,jn
          inm=inm+1
          ZFGSCNM(ifl,jn) = ZFGSCNM(ifl,jn)&
           &+ (_ONE_+REAL(MIN(1,ABS(jm)),JPRB) )&
           &*(ZGSPA2(NSPINDXG(inm),jfie)**2)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
ENDDO

!      Divide by the number of samples to get the power spectrum

DO j=1,1+inf3d*NFLEVG
  ZFGSCNM(j,:) = ZFGSCNM(j,:)/REAL(N_FCDIFFS,JPRB)
ENDDO

!      Apply a gridpoint mask to remove sampling noise

IF (LCORCOSU) THEN
  IF (LMESSP) THEN
!         broadcast the required Legendre polynomials
    IBFLEN=NDGNH*(2*NTMAX)
    ITAG=MTAGFCE+4
    IF (MYSETW==NPROCM(0)) THEN
      ZPNM0(:,:)=_ZERO_
      ZPNM0(1:NDGNH,1:2*NTMAX)=RPNM(1:NDGNH,1:2*NTMAX)
      DO JROC=1,NPRTRW-1
        ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
        CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
        CALL MPE_SEND(ZPNM0,IBFLEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
        IF (IERR<0) CALL ABOR1(' SUJBWAVGEN : ERROR IN MPE_SEND')
      ENDDO
    ELSE
      CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
      CALL MPE_RECV(ZPNM0,IBFLEN,MREALT,NPRCIDS(IRECV),&
       &ITAG,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
      IF (IERR<0) CALL ABOR1(' SUJBWAVGEN : ERROR IN MPE_RECV')
      IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUJBWAVGEN : RECEIVED'//&
       &' MESSAGE LENGTH OF WRONG SIZE')
    ENDIF
  ELSE
    ZPNM0(1:NDGNH,1:2*NTMAX)=RPNM(1:NDGNH,1:2*NTMAX)
  ENDIF

  CALL SUJBCOSU(1,1,1+inf3d*NFLEVG,ZPNM0,ZFGSCNM,1+inf3d*NFLEVG)
ENDIF

!       Make sure ZFGSCNM represents a correlation function, then
!       take the inverse square root, as required by JGHCOR.

DO j=1,1+inf3d*NFLEVG
  zpole = 0._JPRB
  DO jn=0,NSMAX
    zpole = zpole + ZFGSCNM(j,jn)
  ENDDO
  DO jn=0,NSMAX
    ZFGSCNM(j,jn) = SQRT( zpole*REAL(2*jn+1,JPRB) / ZFGSCNM(j,jn) )
  ENDDO
ENDDO

!       Copy ZFGSCNM to their proper places in FGSCNM
!==========================================================
write (0,*) 'skipping overwrite of FGSCNM'
GOTO 1234
!==========================================================

DO jlev=1,NFLEVG
  FGSCNM(jlev         ,:) = ZFGSCNM(jlev         ,:)
  FGSCNM(jlev+  NFLEVG,:) = ZFGSCNM(jlev+  NFLEVG,:)
  FGSCNM(jlev+2*NFLEVG,:) = ZFGSCNM(jlev+2*NFLEVG,:)
  FGSCNM(jlev+3*NFLEVG,:) = ZFGSCNM(jlev+3*NFLEVG,:)
  FGSCNM(jlev+4*NFLEVG,:) = ZFGSCNM(jlev+4*NFLEVG,:)
ENDDO

FGSCNM(1+5*NFLEVG,:) = ZFGSCNM(1+inf3d*NFLEVG,:)
!==========================================================
1234 CONTINUE
!==========================================================

!       Update the vertical correlations

WRITE (NULOUT,*) 'Calculate/Update Vertical Correlations'

DO j=1,N_FCDIFFS
  IF (LJBWFDMEM) THEN
    SPA3(:,:,:) = ZSP3MEM(:,:,:,j)
    SPA2(:,:)   = ZSP2MEM(:,:,j)
  ELSE
    clfile = CINFCDF
    WRITE (clfile(7:9),'(I3.3)') j
    CALL READVEC  (clfile)
  ENDIF
  CALL BALSTAT  (NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
  CALL BALVERTI (ZZP)

  SPA3(:,:,:)    = SPA3(:,:,:) - ZSPAVG3(:,:,:)
  SPA2(:,:)      = SPA2(:,:)   - ZSPAVG2  (:,:)

  CALL STEPO('0AA00GAG0')

  CALL JGHCOR (.true.,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,1,NSPEC2,NVALUE)

  ZSPA3(:,:,:) = SPA3(:,:,:)
  ZSPA2(:,:)   = SPA2(:,:)

  DO JSCALE=1,N_WAVELET_SCALES+1
    MSCALE=JSCALE
    SPA3(:,:,:) = ZSPA3(:,:,:)
    SPA2(:,:)   = ZSPA2(:,:)
    CALL WAVXFORM (JSCALE,SPA3,SPA2)

    zpole = 0._JPRB
    DO jn=0,NSMAX
      IF (JSCALE > N_WAVELET_SCALES) THEN
        zfilt = WAVELET_FILTERS(JN,N_WAVELET_SCALES)
      ELSEIF (JSCALE == 1) THEN
        zfilt = _ONE_-WAVELET_FILTERS(JN,JSCALE)
      ELSE
        zfilt = (_ONE_-WAVELET_FILTERS(JN,JSCALE))&
         &*WAVELET_FILTERS(JN,JSCALE-1)
      ENDIF
      zpole = zpole + (2*jn+1)*zfilt
    ENDDO
    zpole = _ONE_/SQRT(zpole)
    SPA3(:,:,:) = SPA3(:,:,:) * zpole
    SPA2(:,:)   = SPA2(:,:)   * zpole

    CALL STEPO ('0AA00R000')
    CALL MPE_BARRIER (ierr)
  ENDDO
ENDDO

!       Deallocate memory for input vectors

IF (LJBWFDMEM) THEN
  DEALLOCATE (ZSP3MEM)
  DEALLOCATE (ZSP2MEM)
ENDIF

!       Add in contributions from other PEs
!       (NB: This is not reproducable for different numbers of PEs.)

DO JSCALE=1,N_WAVELET_SCALES+1
  CALL GATHERMAT (VCORVO (JSCALE)%MATS,  VCORVO (JSCALE)%SAMPAV,&
   &VCORVO (JSCALE)%NSAMPS,VCORVO (JSCALE)%NPTOT,&
   &VCORVO (JSCALE)%NLEVS)
  CALL GATHERMAT (VCORTPS(JSCALE)%MATS,  VCORTPS(JSCALE)%SAMPAV,&
   &VCORTPS(JSCALE)%NSAMPS,VCORTPS(JSCALE)%NPTOT,&
   &VCORTPS(JSCALE)%NLEVS)
  CALL GATHERMAT (VCORD  (JSCALE)%MATS,  VCORD  (JSCALE)%SAMPAV,&
   &VCORD  (JSCALE)%NSAMPS,VCORD  (JSCALE)%NPTOT,&
   &VCORD  (JSCALE)%NLEVS)
  CALL GATHERMAT (VCORQ  (JSCALE)%MATS,  VCORQ  (JSCALE)%SAMPAV,&
   &VCORQ  (JSCALE)%NSAMPS,VCORQ  (JSCALE)%NPTOT,&
   &VCORQ  (JSCALE)%NLEVS)
  IF (LSPO3)&
   &CALL GATHERMAT (VCORO3(JSCALE)%MATS,  VCORO3(JSCALE)%SAMPAV,&
   &VCORO3(JSCALE)%NSAMPS,VCORO3(JSCALE)%NPTOT,&
   &VCORO3(JSCALE)%NLEVS)
ENDDO

!       Force the vertical matrices to be correlation matrices

!mf   DO JSCALE=1,N_WAVELET_SCALES+1
!mf     CALL FORCECMAT (VCORVO (JSCALE)%MATS,  VCORVO (JSCALE)%NPTOT,
!mf  &                  VCORVO (JSCALE)%NLEVS)
!mf     CALL FORCECMAT (VCORTPS(JSCALE)%MATS,  VCORTPS(JSCALE)%NPTOT,
!mf  &                  VCORTPS(JSCALE)%NLEVS)
!mf     CALL FORCECMAT (VCORD  (JSCALE)%MATS,  VCORD  (JSCALE)%NPTOT,
!mf  &                  VCORD  (JSCALE)%NLEVS)
!mf     CALL FORCECMAT (VCORQ  (JSCALE)%MATS,  VCORQ  (JSCALE)%NPTOT,
!mf  &                  VCORQ  (JSCALE)%NLEVS)
!mf     IF (LSPO3)
!mf  &    CALL FORCECMAT (VCORO3(JSCALE)%MATS,  VCORO3(JSCALE)%NPTOT,
!mf  &                    VCORO3(JSCALE)%NLEVS)
!mf   ENDDO

!       Write the vertical correlations

CALL SUJBWAVWRI

RETURN

CONTAINS
SUBROUTINE GATHERMAT (PVCXMATS,PVCXSAMPAV,KVCXNSAMPS,KVCXNPTOT, KVCXNLEVS)

USE YOMMP    , ONLY : MYPROC,NPRCIDS
USE YOMMPI   , ONLY : MINTET,MREALT



INTEGER_M, INTENT(IN)                 :: KVCXNPTOT, KVCXNLEVS
INTEGER_M, DIMENSION(KVCXNPTOT)                  :: KVCXNSAMPS,INSAMP
REAL_B,    DIMENSION(KVCXNPTOT)                  :: PVCXSAMPAV,ZAVGS
REAL_B, DIMENSION(KVCXNPTOT,KVCXNLEVS,KVCXNLEVS) :: PVCXMATS,ZMATS

INTEGER_M :: IMASTER,ITAG,IERR,IMSGLEN,ISENDR,ITAGR,JROC

DO J=1,KVCXNPTOT
  PVCXMATS(J,:,:) = PVCXMATS(J,:,:) * REAL(KVCXNSAMPS(J),JPRB)
  PVCXSAMPAV(J)   = PVCXSAMPAV(J)   * REAL(KVCXNSAMPS(J),JPRB)
ENDDO

IMASTER=1
ITAG=1234567

IF (MYPROC /= IMASTER) THEN
  CALL MPE_SEND(PVCXMATS,SIZE(PVCXMATS),MREALT,&
   &NPRCIDS(IMASTER),ITAG,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR IN MPE_SEND')

  CALL MPE_SEND(PVCXSAMPAV,SIZE(PVCXSAMPAV),MREALT,&
   &NPRCIDS(IMASTER),ITAG+1,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR IN MPE_SEND')

  CALL MPE_SEND(KVCXNSAMPS,SIZE(KVCXNSAMPS),MINTET,&
   &NPRCIDS(IMASTER),ITAG+2,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR IN MPE_SEND')
ELSE
  DO JROC=1,NPROC
    IF (NPRCIDS(JROC) /= NPRCIDS(MYPROC)) THEN
      CALL MPE_RECV(ZMATS,SIZE(ZMATS),MREALT,NPRCIDS(JROC),&
       &ITAG,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
      IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR MPE_RECV')
      PVCXMATS(:,:,:) = PVCXMATS(:,:,:) + ZMATS(:,:,:)

      CALL MPE_RECV(ZAVGS,SIZE(ZAVGS),MREALT,NPRCIDS(JROC),&
       &ITAG+1,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
      IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR MPE_RECV')
      PVCXSAMPAV(:) = PVCXSAMPAV(:) + ZAVGS(:)

      CALL MPE_RECV(INSAMP,SIZE(INSAMP),MINTET,NPRCIDS(JROC),&
       &ITAG+2,0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
      IF (IERR < 0) CALL ABOR1('sujbwavgen: ERROR MPE_RECV')
      KVCXNSAMPS(:) = KVCXNSAMPS(:) + INSAMP(:)
    ENDIF
  ENDDO

  DO J=1,KVCXNPTOT
    PVCXMATS(J,:,:) = PVCXMATS(J,:,:) / REAL(KVCXNSAMPS(J),JPRB)
    PVCXSAMPAV(J)   = PVCXSAMPAV(J)   / REAL(KVCXNSAMPS(J),JPRB)
  ENDDO
ENDIF

CALL BROADCREAL (PVCXMATS,  SIZE(PVCXMATS),  IMASTER,ITAG)
CALL BROADCREAL (PVCXSAMPAV,SIZE(PVCXSAMPAV),IMASTER,ITAG+1)
CALL BROADCINT  (KVCXNSAMPS,SIZE(KVCXNSAMPS),IMASTER,ITAG+2)

RETURN
END SUBROUTINE GATHERMAT

SUBROUTINE FORCECMAT (PVCXMATS, KVCXNPTOT, KVCXNLEVS)

!         force the vertical matrices to be correlation matrices

USE YOMMP    , ONLY : MYPROC,NPRCIDS
USE YOMMPI   , ONLY : MINTET,MREALT



INTEGER_M, INTENT(IN)                 :: KVCXNPTOT, KVCXNLEVS
REAL_B, DIMENSION(KVCXNPTOT,KVCXNLEVS,KVCXNLEVS) :: PVCXMATS
REAL_B, DIMENSION(KVCXNPTOT,KVCXNLEVS)           :: ZDIAG

INTEGER_M :: J1, J2

DO J1=1,KVCXNLEVS
  ZDIAG(:,J1) = _ONE_/SQRT(PVCXMATS(:,J1,J1))
ENDDO

DO J1=1,KVCXNLEVS
  DO J2=1,KVCXNLEVS
    PVCXMATS(:,J2,J1) = PVCXMATS(:,J2,J1)*ZDIAG(:,J2)*ZDIAG(:,J1)
  ENDDO
ENDDO

RETURN
END SUBROUTINE FORCECMAT

END SUBROUTINE SUJBWAVGEN
