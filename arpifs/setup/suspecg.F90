SUBROUTINE SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,&
     &PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,LDINOR,LDSPOR)


#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULERR
USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVL   ,NFLEVG   ,&
            &NFGPUA   ,NSMAX    ,NSPECG   ,NSPEC2G  ,NSPEC2   ,&
            &NS3D     ,NS2D     ,LGPQ     ,LGPO3    ,LSPQ     ,&
            &LSPO3    ,LSPL     ,LSPI     ,LGPQIN   ,NFPASS  ,NFLSUR
USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,NPRTRW   ,LFULLIMP
USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,&
            &CFNFGI   ,CFNANI
USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,&
            &NGRBLNSP ,NGRBD    ,NGRBO3
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTRIN   ,&
            &NFLDIN   ,NINTYPE  ,NPROCM   ,NPTRLL   ,NBSETLEV ,&
            &NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMVFP   , ONLY : LSPINT
USE YOMFIMP  , ONLY : SPVORX, SPTX, SPSPX, SPDIVX
USE MPL_MODULE

#ifdef DOC

!**** *SUSPECG*  - Initialize the spectral fields from GRIB.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPECG(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 5 the CFNPL file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.  GRIBEX - GRIB decoding routine
!     ----------  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC and CPREP1)
!        R. El Khatib : 95-01-31 new option KFILE=5
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        J.N Thepaut : 96-01-31 new option KFILE=6,7
!        M. Fisher : 97-05-01 Set PSPSV to zero
!        Modified 97-11-28 by E.Holm (Ozone included)
!        M. Hamrud : 98-05-20 Distribute GRIB decoding
!        M.Hamrud  : 98-08-10 Internal int. from low to high resolution
!        E.Holm    : 98-11-06 Ozone included in internal interpolation
!        D.Dent    : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     DUMMY LOGICAL SCALARS
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B :: PSPT  (:,:),PSPQ  (:,:)
REAL_B :: PSPO3 (:,:),PSPW  (:,:)
REAL_B :: PSPS  (:,:),PSPSPD(:,:)
REAL_B :: PSPSVD(:,:)
REAL_B :: PSPSV (:,:,:)
REAL_B :: PSPSP (:),PSPOR(:)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZFLD(NSPEC2G)

INTEGER_M :: IGRIB(NSPEC2G+500),IGRIBS(NSPEC2G+500)
INTEGER_M :: ISEC0(2),ISEC1(55),ISEC2(22+(NDGENG-NDGSAG+1)),ISEC3(2),ISEC4(42)

REAL_B :: ZFPDAT(4*NSPECG)
REAL_B :: ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
REAL_B,ALLOCATABLE :: ZSPQ(:,:),ZSPO3(:,:)
CHARACTER*16 CLFN
CHARACTER*1 CLDMODE
INTEGER_M :: IGRIBIO(6,(NS3D+NFGPUA)*NFLEVG+NS2D)
INTEGER_M :: IDIST(NSPEC2G)
LOGICAL LLEOFP(NPROC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, I1SPEC, I2SPEC, IBSET, IERR, IFLD, IFLDIN,&
             &IGRIBLEN, IGRIBLENS, II, ILAST, ILEN, ILEVEL, &
             &ILOCLV, ILONS, ILRECV, IPARAM, IRCV, &
             &IRET, ISHMAX, ISMAXI, ISND, &
             &ISTRIN, ITAG, IUNITSH, IWORD, J, JA, &
             &JFLD, JLEV, JM, JN, JNM, JROC, JF, JV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLALLREAD, LLEOF, LLFCALL, LLFOUND, LLREAD, LLSPINT


!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FROM GRIB FILE.
!              ------------------------------------------


LLSPINT=LSPINT.AND.(KFILE == 6.OR.KFILE == 7)

II=0
DO JM=0,NSMAX
  DO JN=JM,NSMAX
    IDIST(II+1)=NDIM0G(JM)+(JN-JM)*2
    IDIST(II+2)=NDIM0G(JM)+(JN-JM)*2+1
    II=II+2
  ENDDO
ENDDO

! Initialise igribio data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to receive this field
!   4 - local level for receiving bset
!   5 - processor directed to perform grib input
!   6 - indicator to show field has been read

!   2d variables

!     orography

LDSPOR=.FALSE.
I=0

IF( LDINOR )THEN
  LDSPOR=.TRUE.
  I=I+1
  IGRIBIO(1,I)=NGRBZ
  IGRIBIO(2,I)=1
  IGRIBIO(3,I)=NBSETSP
  IGRIBIO(4,I)=1
ENDIF

!     surface pressure

I=I+1
IGRIBIO(1,I)=NGRBLNSP
IGRIBIO(2,I)=1
IGRIBIO(3,I)=NBSETSP
IGRIBIO(4,I)=1

!   3d variables

DO JLEV=1,NFLEVG

!     temperature

  I=I+1
  IGRIBIO(1,I)=NGRBT
  IGRIBIO(2,I)=JLEV
  IGRIBIO(3,I)=NBSETLEV(JLEV)
  IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1

!     specific humidity
!     spectral humidity is required if grid-point fields do not exist

  IF(LSPQ.OR.(LGPQ.AND..NOT.LGPQIN).OR.(LGPQ.AND.LLSPINT))THEN
    I=I+1
    IGRIBIO(1,I)=NGRBQ
    IGRIBIO(2,I)=JLEV
    IGRIBIO(3,I)=NBSETLEV(JLEV)
    IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDIF

!     ozone
!     spectral ozone is needed in data assimilation

  IF(LSPO3.OR.(LGPO3.AND.LLSPINT))THEN
    I=I+1
    IGRIBIO(1,I)=NGRBO3
    IGRIBIO(2,I)=JLEV
    IGRIBIO(3,I)=NBSETLEV(JLEV)
    IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDIF

!     vorticity

  I=I+1
  IGRIBIO(1,I)=NGRBVO
  IGRIBIO(2,I)=JLEV
  IGRIBIO(3,I)=NBSETLEV(JLEV)
  IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1

!     divergence

  I=I+1
  IGRIBIO(1,I)=NGRBD
  IGRIBIO(2,I)=JLEV
  IGRIBIO(3,I)=NBSETLEV(JLEV)
  IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
ENDDO

ISHMAX=I
IGRIBIO(6,1:ISHMAX)=0


ISTRIN=NSTRIN
ISTRIN=MIN(NSTRIN,NPROC)
IF( ISTRIN == 0 )THEN
  ISTRIN=NPROC
ENDIF
IF( NFLDIN == 0 )THEN
  IFLDIN=ISHMAX
ELSE
  IFLDIN=MIN(NFLDIN,ISHMAX)
ENDIF
IFLDIN=MAX(1,MIN(IFLDIN,NCOMBFLEN/NSPEC2G))
IFLDIN=MIN(IFLDIN,NPROC)
IF( NPROC == 1 )THEN
  ISTRIN=1
  IFLDIN=1
ENDIF



IUNITSH=NINISH

WRITE(UNIT=NULOUT,FMT='(A)') ' READ SPECTRAL DATA FROM GRIB '
IF(LLSPINT) WRITE(NULOUT,'(A)')' INPUT DATA AT DIFFERENT RESOLUTION'
IF (KFILE == 0) THEN
  CLFN=CFNISH
  WRITE(UNIT=NULOUT,FMT='(A,A)')' INITIAL DATA TO BE READ FROM FILE ',CLFN
ELSEIF (KFILE == 1) THEN
  CLFN=CFNGSH
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' STARTING POINT FOR MINIMIZATION TO BE READ FROM FILE ',CLFN
ELSEIF (KFILE == 2) THEN
  CLFN=CFNRF
  WRITE(UNIT=NULOUT,FMT='(A,A)')' REFERENCE DATA TO BE READ FROM FILE ',CLFN
ELSEIF (KFILE == 5) THEN
  CLFN=CFNPL
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' PRE-PROCESSED SPECTRAL DATA TO BE READ FROM FILE ',CLFN
ELSEIF (KFILE == 6) THEN
  CLFN=CFNFGI
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' LOW RESOLUTION FG TO BE READ FROM FILE ',CLFN
ELSEIF (KFILE == 7) THEN
  CLFN=CFNANI
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' LOW RESOLUTION AN TO BE READ FROM FILE ',CLFN
ELSE
  WRITE(NULERR,'('' INVALID ARGUMENT TO SUSPECG, KFILE='',I3)')KFILE
  CALL ABOR1(' INVALID ARGUMENT TO SUSPECG ')
ENDIF

IF( MYPROC == 1.AND. ISHMAX > 0 )THEN
  CALL PBOPEN(IUNITSH,CLFN,'r',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'("SUSPECG: PROBLEM IN PBOPEN, IRET=",I3,&
     &" FILE=",A)')IRET,CLFN
    CALL ABOR1('SUSPECG: PROBLEM IN PBOPEN')
  ENDIF
ENDIF

I1SPEC=4*NSPECG*NINTLEN
I2SPEC=NSPEC2G

IF (LLSPINT) THEN
  LLFCALL=.FALSE.
ELSE
  LLFCALL=.TRUE.
ENDIF
LLEOF=.FALSE.
ILAST=NPROC
LLEOFP(:)=.FALSE.

DO

  IF(ILAST == 0) EXIT
  IF(LLEOF) THEN
    ILAST=0
    IGRIBLENS=1
    IGRIBS(1)=ILAST
  ENDIF
  IF( MYPROC == 1.AND. ISHMAX > 0 )THEN
    DO JROC=1,NPROC
      ITAG=MTAGDISTSP+JROC
      IF( JROC <= IFLDIN )THEN
        IF(.NOT.LLEOF) THEN
          CALL PBGRIB(IUNITSH,IGRIBS,I1SPEC,ILONS,IRET)
          IF(IRET == -1) THEN
            LLEOF=.TRUE.
            IGRIBLENS=1
            ILAST=JROC-1
            IGRIBS(1)=ILAST
          ELSEIF(IRET < 0) THEN
            WRITE(NULERR,'("SUSPECG: PROBLEM IN PBGRIB, IRET=",I3,&
             &" FILE=",A)')IRET,CLFN
            CALL ABOR1('SUSPECG: PROBLEM IN PBGRIB')
          ELSE
            IGRIBLENS=(ILONS+(NINTLEN-1))/NINTLEN
          ENDIF
        ENDIF
      ELSEIF( .NOT.LLEOF )THEN
        IGRIBLENS=2
        IGRIBS(1:2)=0
      ENDIF
      ISND=JROC
      IF(ISND /= MYPROC.AND..NOT.LLEOFP(JROC)) THEN
        CALL MPL_SEND(IGRIBS(1:IGRIBLENS),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='SUSPECG:')
        IF(IGRIBLENS == 1) LLEOFP(JROC)=.TRUE.
      ELSE
        IGRIBLEN=IGRIBLENS
        IGRIB(1:IGRIBLEN)=IGRIBS(1:IGRIBLEN)
      ENDIF
    ENDDO
  ELSEIF (ISHMAX > 0 .AND. .NOT.LLEOF) THEN
    ITAG=MTAGDISTSP+MYPROC
    IRCV=1
    CALL MPL_RECV(IGRIB(1:I1SPEC),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
     & KOUNT=ILRECV,CDSTRING='SUSPECG:')
    IGRIBLEN=ILRECV
    IF(ILRECV == 1) THEN
      LLEOF=.TRUE.
      ILAST=IGRIB(1)
    ENDIF
  ENDIF

  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SUSPECG:')
  ENDIF


  LLREAD=MYPROC <= MIN(ILAST,IFLDIN)

  IF( LLREAD )THEN


    CLDMODE='D'
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
     &ZFPDAT,I2SPEC,IGRIB,IGRIBLEN,IWORD,CLDMODE,IERR)

    IF( IERR /= 0 )THEN
      WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM GRIBEX = ",I6)')IERR
      CALL ABOR1(' SUSPECG : ERROR ON GRIBEX')
    ENDIF
    IF (LLSPINT) THEN
      ISMAXI=ISEC2(2)
      CALL SUB_SPINT(ZFPDAT,I2SPEC,ISMAXI,NSMAX)
    ENDIF

    IPARAM=ISEC1(6)
    ILEVEL=ISEC1(8)
    IF( IPARAM == NGRBZ )THEN
      ILEVEL=1
    ENDIF
    IF (NPRINTLEV >= 1) THEN
      WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,&
       &" READ FROM SPECTRAL DATA FILE")') IPARAM,ILEVEL
    ENDIF

!      check some parameters

    IF( ISEC2(2) /= NSMAX .AND. .NOT. LLSPINT )THEN
      WRITE(NULERR,*) ' RESOLUTION OF MODEL ',NSMAX &
       &,' ,OF INITIAL DATA ',ISEC2(2)
      CALL ABOR1(' SUSPECG: DATA HAS INCORRECT RESOLUTION')
    ENDIF
    IF( ILEVEL > NFLEVG )THEN
      WRITE(NULERR,*) ' NFLEVG=',NFLEVG,' INITIAL DATA LEVEL=',ILEVEL
      CALL ABOR1(' SUSPECG: DATA HAS INVALID LEVEL')
    ENDIF

!      record/communicate field index

    LLFOUND=.FALSE.
    IFLD=0
    DO J=1,ISHMAX
      IF( IGRIBIO(1,J) == IPARAM .AND.IGRIBIO(2,J) == ILEVEL )THEN
        IFLD=J
        LLFOUND=.TRUE.
      ENDIF
    ENDDO
    IF( .NOT.LLFOUND )THEN
      WRITE(NULOUT,'("SUSPECG: SKIPPING OVER FIELD,",&
       &"GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
    ENDIF
  ELSE
    IFLD=0
  ENDIF

  IF( NPROC > 1 )THEN
    DO JROC=1,NPROC
      ISND =JROC
      ITAG=MTAGDISTSP
      CALL MPL_SEND(IFLD,KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='SUSPECG:')
    ENDDO
  ENDIF

!     copy field (and reorder)
  IF(IFLD /= 0) THEN
    II=0
    DO JN=0,NSMAX
      ZFPDAT(II+2)=_ZERO_
      II=II+2
    ENDDO
    DO JNM=1,NSPEC2G
      ZFLD(IDIST(JNM))=ZFPDAT(JNM)
    ENDDO

!     send spectral fields to processors

    IBSET=IGRIBIO(3,IFLD)
    DO JA=1,NPRTRW
      ILEN = NPOSSP(JA+1)-NPOSSP(JA)
      IF( ILEN > 0 )THEN
        CALL SET2PE(ISND,0,0,JA,IBSET)
        ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
        IF( NPROC > 1 )THEN
          CALL MPL_SEND(ZFLD(NPOSSP(JA):NPOSSP(JA+1)-1), &
             & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='SUSPECG:')
        ENDIF
      ENDIF
    ENDDO

  ENDIF


  DO JFLD=1,NPROC

    IF( NPROC > 1 )THEN
      ILEN=1
      IRCV=JFLD
      ITAG=MTAGDISTSP
      CALL MPL_RECV(IFLD,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
       & KOUNT=ILRECV,CDSTRING='SUSPECG:')
      IF (ILRECV /= ILEN ) THEN
        CALL ABOR1(' SUSPECG:ERROR IN MPL_RECV (IFLD)')
      ENDIF
    ENDIF

    IF(IFLD /= 0) THEN
      IGRIBIO(6,IFLD)=1
      IPARAM=IGRIBIO(1,IFLD)
      ILEVEL=IGRIBIO(2,IFLD)
      IBSET =IGRIBIO(3,IFLD)
      ILOCLV=IGRIBIO(4,IFLD)

      IF( IBSET == MYSETV )THEN

        IF( NSPEC2 > 0 )THEN
          IRCV=JFLD
          ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
          IF( NPROC > 1 )THEN
            CALL MPL_RECV(ZFLD(1:NSPEC2),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
             & KOUNT=ILEN,CDSTRING='SUSPECG:')
            IF( ILEN /= NSPEC2 )THEN
              CALL ABOR1(' SUSPECG: INVALID RECEIVE MESSAGE LENGTH')
            ENDIF
          ENDIF
        ENDIF

        IF    ( IPARAM == NGRBZ )THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPOR(J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
        ELSEIF( IPARAM == NGRBT )THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPT(ILOCLV,J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
          IF(LFULLIMP)THEN
            DO J=1,NSPEC2
              SPTX(ILOCLV,J)=ZFLD(J)
            ENDDO
          ENDIF
        ELSEIF( IPARAM == NGRBQ.AND..NOT.LGPQ) THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPQ(ILOCLV,J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
        ELSEIF( IPARAM == NGRBQ.AND.LGPQ.AND.(.NOT.LGPQIN.OR.LLSPINT))THEN
          CONTINUE
        ELSEIF( IPARAM == NGRBO3.AND..NOT.LGPO3) THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPO3(ILOCLV,J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
        ELSEIF( IPARAM == NGRBO3.AND.LGPO3.AND.LLSPINT)THEN
          CONTINUE
        ELSEIF( IPARAM == NGRBVO )THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPVOR(ILOCLV,J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
          IF(LFULLIMP)THEN
            DO J=1,NSPEC2
              SPVORX(ILOCLV,J)=ZFLD(J)
            ENDDO
          ENDIF
        ELSEIF( IPARAM == NGRBLNSP )THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPSP(J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
          IF(LFULLIMP)THEN
            DO J=1,NSPEC2
              SPSPX(J)=ZFLD(J)
            ENDDO
          ENDIF
        ELSEIF( IPARAM == NGRBD )THEN
!$OMP PARALLEL DO PRIVATE(J)
          DO J=1,NSPEC2
            PSPDIV(ILOCLV,J)=ZFLD(J)
          ENDDO
!$OMP END PARALLEL DO
          IF(LFULLIMP)THEN
            DO J=1,NSPEC2
              SPDIVX(ILOCLV,J)=ZFLD(J)
            ENDDO
          ENDIF
        ELSE
          CALL ABOR1(' SUSPECG: INVALID IPARAM RECEIVED')
        ENDIF


!      1.5  INITIALIZE GRID-POINT FIELD FROM SPECTRAL
        IF( IPARAM == NGRBQ.AND.LGPQ.AND.(.NOT.LGPQIN.OR.LLSPINT))THEN
          IF(.NOT.ALLOCATED(ZSPQ)) THEN
            ALLOCATE(ZSPQ(NFLEVL,NSPEC2))
            ZSPQ(:,:) = _ZERO_
          ENDIF
          DO J=1,NSPEC2
            ZSPQ(ILOCLV,J)=ZFLD(J)
          ENDDO
        ELSEIF( IPARAM == NGRBO3.AND.LGPO3.AND.LLSPINT)THEN
          IF(.NOT.ALLOCATED(ZSPO3)) THEN
            ALLOCATE(ZSPO3(NFLEVL,NSPEC2))
            ZSPO3(:,:) = _ZERO_
          ENDIF
          DO J=1,NSPEC2
            ZSPO3(ILOCLV,J)=ZFLD(J)
          ENDDO
        ENDIF
      ENDIF
    ENDIF

  ENDDO


! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING='SUSPECG:')
  ENDIF

ENDDO

IF( NPROC > 1 )THEN
  CALL MPL_BARRIER(CDSTRING='SUSPECG:')
ENDIF

IF( MYPROC == 1.AND. ISHMAX > 0 )THEN
  CALL PBCLOSE(IUNITSH,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'(A,I2)')'SUSPECG: PROBLEM IN PBCLOSE, IRET=',IRET
    CALL ABOR1('SUSPECG: PROBLEM IN PBCLOSE')
  ENDIF
ENDIF

IF( ISHMAX > 0 )THEN
  LLALLREAD=.TRUE.
  DO J=1,ISHMAX
    IF( IGRIBIO(6,J) /= 1 )THEN
      WRITE(NULERR,'("SUSPECG: MISSING FIELD, GRIB CODE=",I3)') IGRIBIO(1,J)
      LLALLREAD=.FALSE.
    ENDIF
  ENDDO
  IF( .NOT.LLALLREAD )THEN
    CALL ABOR1('SUSPECG: MISSING FIELDS')
  ENDIF
ENDIF

IF(ALLOCATED(ZSPQ)) THEN
  CALL SUSPGPG(ZSPQ,NGRBQ,LLFCALL)
  LLFCALL = .FALSE.
  IF(ALLOCATED(ZSPQ)) DEALLOCATE(ZSPQ)
ENDIF

IF(ALLOCATED(ZSPO3)) THEN
  CALL SUSPGPG(ZSPO3,NGRBO3,LLFCALL)
  LLFCALL = .FALSE.
  IF(ALLOCATED(ZSPO3)) DEALLOCATE(ZSPO3)
ENDIF

!*       1.6   LIQUID WATER
IF (LSPL) THEN
!$OMP PARALLEL DO PRIVATE(JN,JF)
  DO JN=1,NSPEC2
    DO JF=1,NFLSUR
      PSPW(JF,JN)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       1.7   ICE
IF (LSPI) THEN
!$OMP PARALLEL DO PRIVATE(JN,JF)
  DO JN=1,NSPEC2
    DO JF=1,NFLSUR
      PSPS(JF,JN)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       1.8   SCALAR VARIABLES
IF(NFPASS /= 0) THEN
!$OMP PARALLEL DO PRIVATE(JN,JF,JV)
  DO JN=1,NSPEC2
    DO JV=1,NFPASS
      DO JF=1,NFLSUR
        PSPSV(JF,JN,JV)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPECG
