SUBROUTINE SCAN2MAD(CDCONF)

!**** *SCAN2MAD* - Grid-point space computations (adjoint)

!     Purpose. Computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MAD(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        -------------------- 

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   GP_MODEL_AD - Adjoint model
!                  COBSAD  - non-lagged part of obs. computations
!                  COBSLGAD- lagged part of obs. computations
!                  QNEGHYP - confine humidity to physical quantity
!                  QNEGHYPAD - confine humidity to physical quantity adjoint

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-04-01
!        Bill Heckley and Mats Hamrud - 31:03:92 io schem
!        Drasko Vasiljevic and Mats Hamrud - 31:03:92 io schem
!        Laurent Labbe - 15:04:93 orography as control var. (SC2CGAP,CPG2AD)
!        Mats hamrud   - 93-11-19 (use only one Fourier file)
!        J.N.Thepaut - 94-05-18 Humidity control in var. job
!        Mats Hamrud - 94-11-02 New transform for Jb computaions
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        F.Bouttier 95-12-07 change COBSLAGAD interface
!        Modified 96-02-20 L. Isaksen  : Message passing option added
!        Modified 97-04-04 M. Janiskova : spectral transforms for rad.coef.
!        Modified 97-12-18 E. Holm: Ozone included in Eulerian model
!                                   for data assimilation
!        Modified 98-03-04 C. Temperton : bugfix for adjoint of SWE
!        Modified 98-01-21 K. YESSAD : add dummy arguments to SLEXTPOLAD.
!        Modified 98-10-22 C. Temperton : adjoint of semi-Lagrangian SWE
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 98-10-27 G. Mozdzynski : load grid-point trajectory
!        Modified 99-01-26 C. Temperton : NTRSLTYPE=2
!        Modified 99-02-01 M. Charron : non-hydrostatic
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-03-18 C. Temperton: Add code for the case
!                                        (LMESSP.AND.LSLAG)
!        Modified 99-08    D.Salmond   : Remove NSLBCT for LMESSP=.TRUE.
!        Modified 99-10-19 C. Temperton : adjoint of 3D semi-Lagrangian !!
!        Modified 00-03-07 C. Temperton : bugfix for SWE
!        Modified 00-08-11 Y. Tremolet  : use module TRAJECTORY
!        Modified 00-07-19 G. Mozdzynski: bit reproducibility support
!        Modified 00-10-26 M. Fisher: wavelet Jb and Jb vertical coordinate
!        Modified 00-10-25 M.Hamrud     : Transform package
!        C. Fischer   01-03-06: Merge LAM version into global code
!        Modified 01-06-20 D.Salmond   : Introduce GP_MODEL_AD
!        Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!        Modified 02-09-30 P. Smolikova : Interface to SC2CGAP for d4 in NH
!        Modified 03-06-02 C. Soci : nullify GPP when reallocated
!        C. Fischer : 03-06-03 use igpcomp/ngptot_cap in call to cobs for LAM/Jo
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
           &NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,&
           &NG2D5    ,NG3D5    ,NGT0     ,NGT1     ,LSPQ     ,&
           &LSPO3    ,NG2D0    ,NG3D0    ,NGPBLKS  ,&
           &NUNDEFLD ,NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL   ,NDGENL
USE YOMCT0   , ONLY : NCONF    ,LOBS     ,LRUBC    ,LSLAG    ,NSTOP    ,&
           &LNHDYN   ,LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB2 ,NFLDOBB1 ,NFLDSLB1
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RATATH   ,RATATX   ,&
           &NLOENG   ,NSTAGP   ,NGPTOT   ,RINDX    ,RINDY    ,&
           &NGPTOT_CAP,NLOENG
USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM 
USE YOMDYN   , ONLY : NSITER    ,NCURRENT_ITER
USE YOMGT0B  , ONLY : GPDEPART
USE YOMMP    , ONLY : NASLB1   ,NSLSTA   ,NSLONL   ,NSLOFF   ,&   
            &NSLPROCS,NSLMPBUFSZ,NSLRPT   ,NSLSPT   ,NSLSENDPOS,&
            &NSLRECVPOS,NSENDPTR,NRECVPTR ,NSLCOMM  ,NSLCORE ,&
            &MYFRSTACTLAT,MYLSTACTLAT     ,NFRSTLOFF
USE YOMLUN   , ONLY : NULOUT
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMMASK  , ONLY : MASK_SL1,MASK_SL2, NFIXSFLD, LSLONDEM
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_GRID
USE YOMOMPDIST , ONLY : LOMPDIST, GT1, GT5,GPP
USE YEMVARGP , ONLY : GVARGP
USE YOEPHLI , ONLY : LPHYLIN
USE PTRGPP , ONLY : MGT1,MUT1,MVT1,MSPT1,MTT1,MQT1,MO3T1,MLT1,MIT1&
                  &,MAT1,MSPDT1,MSVDT1,MSVT1,MVVELPP,MTPP,MGPUA&
                  &,MFLDSGT1&
                  &,MVORT5,MDIVT5,MUT5,MVT5,MUT5L,MVT5L &
                  &,MHVT5,MTT5,MQT5,MO3T5,MLT5,MIT5,MSPDT5,MSVDT5 &
                  &,MHVT5L,MTT5L,MQT5L,MO3T5L,MLT5L,MIT5L,MSPDT5L,MSVDT5L &
                  &,MHVT5M,MTT5M,MQT5M,MO3T5M,MLT5M,MIT5M,MSPDT5M,MSVDT5M &
                  &,MSVT5,MSVT5L,MSVT5M,MSPT5,MSPT5L,MSPT5M,MAT5 &
                  &,MFLDSGT5,MFLDSFLT &
                  &,MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
                  &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
                  &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
                  &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
                  &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0 &
                  &,MFLDSGT0

!    -------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
CHARACTER*9 CDCONF

!    -------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZOBBUF1AUX(:,:,:), ZOBBUF1(:,:)
REAL_B :: ZPARITY(NFLDOBB1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBL, ICEND, IDUM, IOBB1,&
             &IVORT1,IDIVT1,ICSTA,IGPTRAJFLDS, &
             &INUL,IOFF,IPTX,ILFB,JKGLO, &
             &JBLK,JLEV,JROF,IGPCOMP,ICENDE
INTEGER_M :: JFLD

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLALT0, LLDERR

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              ---------------------------------
! RESET of LPHYLIN moved out of CPGLAGAD
!
LPHYLIN=.TRUE.

!*       1.1.1 INITIAL SETUP

IF(CDCONF(3:3) == 'B' .OR. CDCONF(3:3) == 'D')  THEN
  LLDERR=.FALSE.
ELSE
  LLDERR=.TRUE.
ENDIF

LLALT0=.FALSE.

CALL SC2CGAP(MVORT5,MDIVT5,MUT5,MVT5,MUT5L,MVT5L &
  &,MHVT5,MTT5,MQT5,MO3T5,MLT5,MIT5,MSPDT5,MSVDT5 &
  &,MHVT5L,MTT5L,MQT5L,MO3T5L,MLT5L,MIT5L,MSPDT5L,MSVDT5L &
  &,MHVT5M,MTT5M,MQT5M,MO3T5M,MLT5M,MIT5M,MSPDT5M,MSVDT5M &
  &,MSVT5,MSVT5L,MSVT5M,MSPT5,MSPT5L,MSPT5M,INUL,MAT5,INUL &
  &,INUL,INUL,MFLDSGT5,MFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG &
  &,INUL,INUL,INUL,INUL)
CALL SC2CGAP(MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
  &,MHVT0,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
  &,MHVT0L,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
  &,MHVT0M,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
  &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MAT0,INUL,INUL &
  &,INUL,INUL,MFLDSGT0,MFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG &
  &,INUL,INUL,INUL,INUL)

IVORT1   = 1
IDIVT1   = IVORT1+NFLEVG
MGT1     = 1
MUT1     = MGT1
MVT1     = MUT1 +NFLEVG
MSPT1    = MVT1 +NFLEVG
MTT1     = MSPT1+1
IPTX     = MTT1
IF( LSPQ ) THEN
  MQT1   = IPTX +NFLEVG
  IPTX   = MQT1
ELSE
  MQT1   = NUNDEFLD
ENDIF
IF( LSPO3 ) THEN
  MO3T1  = IPTX +NFLEVG
  IPTX   = MO3T1
ELSE
  MO3T1  = NUNDEFLD
ENDIF
IF (LNHDYN) THEN
  MSPDT1= IPTX + NFLEVG
  IPTX = MSPDT1
  MSVDT1= IPTX + NFLEVG
  IPTX = MSVDT1
ELSE
  MSPDT1= NUNDEFLD
  MSVDT1= NUNDEFLD
ENDIF
IF( NFPASS > 0 ) THEN
  MSVT1    = IPTX +NFLEVG
ELSE
  MSVT1    = NUNDEFLD
ENDIF
MFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

IF ( ALLOCATED(GPP)) THEN
  IF (SIZE(GPP,2) < NGT0+NFGPUA) DEALLOCATE(GPP)
ENDIF
IF (.NOT.ALLOCATED(GPP)) THEN
  ALLOCATE (GPP(NPROMA,NGT0+NFGPUA,NGPBLKS))
!$OMP PARALLEL PRIVATE(JBLK,JLEV,JROF)
!$OMP DO
  DO JBLK=1,NGPBLKS
    DO JLEV=1,NGT0+NFGPUA
      DO JROF=1,NPROMA
        GPP(JROF,JLEV,JBLK) = _ZERO_
      ENDDO
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
ENDIF
IGPTRAJFLDS=NG3D5*NFLEVG+NG2D5

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

!    -------------------------------------------------------------------
!*       0.    TRAJECTORY HANDLING.
!              --------------------

IF(.NOT.(LSLAG.AND.NTRSLTYPE <= 1)) THEN
!       (If LSLAG.AND.NTRSLTYPE.LE.1 then this has
!       already been done)
  IF(CDCONF(4:4) /= '0') THEN

    IF( LTRAJGP )THEN
      IF( NG3D0 /= NG3D5.OR. NG2D0 /= NG2D5 )THEN
        WRITE(NULOUT,'("SCAN2MAD:FIELD NUMBER PROBLEM")')
        WRITE(NULOUT,'("SCAN2MAD:NG3D0,NG3D5=",2(2X,I6))')NG3D0,NG3D5
        WRITE(NULOUT,'("SCAN2MAD:NG2D0,NG2D5=",2(2X,I6))')NG2D0,NG2D5
        CALL ABOR1('SCAN2MAD:FIELD NUMBER PROBLEM')
      ENDIF

!             retrieve grid-point trajectory

      IF (.NOT.ALLOCATED(GT5)) ALLOCATE (GT5(NPROMA,IGPTRAJFLDS,NGPBLKS))
      CALL GSTATS(15,0)
      CALL GET_TRAJ_GRID(GT5,IGPTRAJFLDS,NSTEP)
      CALL GSTATS(15,1)
    ELSE
      IF(.NOT.ALLOCATED(GT5)) CALL ABOR1('SCAN2MAD:GT5 NOT ALLOCATED')
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       6.    GRID POINT CALCULATIONS FOR ANALYSIS
!              ------------------------------------

IF(CDCONF(6:6) /= '0')THEN

!*       6.0   COMPUTE ADRESSES


!*       6.1   COMPARISON WITH OBSERVATIONS.

  IF(CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') THEN

!*       6.1.1 LAGGED PART OF GRIDPOINT COMPUTATIONS.

    IF(LOBS)         THEN
      ALLOCATE(ZOBBUF1(NASLB1,NFLDOBB1))
      CALL GSTATS(1042,0)
!$OMP PARALLEL PRIVATE(JFLD)
!$OMP DO SCHEDULE(DYNAMIC,1)
      DO JFLD=1,NFLDOBB1
        ZOBBUF1(:,JFLD) = _ZERO_
      ENDDO
!$OMP END DO
!$OMP END PARALLEL
      CALL GSTATS(1042,1)
      CALL COBSLAGAD(NASLB1,ZOBBUF1)

!*       6.1.2 LAGGED PART

      ZPARITY(1:2*NFLEVG) = -1
      ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
      IF(LSLONDEM)THEN
        IF(.NOT.ALLOCATED(MASK_SL1)) ALLOCATE(MASK_SL1(NASLB1+4))
      ENDIF
      CALL SLEXTPOLAD(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
       &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
       &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
       &IDUM,MASK_SL1,IDUM,&
       &NFLDOBB1,ZOBBUF1,ZPARITY)
! COMMUNICATION NOT NEEDED 

      CALL GSTATS(35,0)

!*       6.1.3 NON-LAGGED PART OF COMPUTATIONS


      CALL GSTATS(1043,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,ICENDE,IBL,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
      DO JKGLO=1,IGPCOMP,NPROMA
        ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
        ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IOFF=JKGLO
        GPP(:,:,IBL) = _ZERO_
        CALL COBSAD(1,ICEND,JKGLO,ICENDE,ZOBBUF1 &
         &,GM(IOFF)&
         &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
         &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
         &,GPP(1,MO3T0,IBL),GPP(1,MSPT0,IBL)&
         &,GPP(1,MLT0,IBL),GPP(1,MIT0,IBL)&
         &,GPP(1,MAT0,IBL))
      ENDDO
!$OMP END DO
!$OMP END PARALLEL
      CALL GSTATS(1043,1)
      LLALT0=.TRUE.
      DEALLOCATE(ZOBBUF1)
            
      IF (LIDMODEL) THEN
        GPDEPART(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:) &
         &+GPP(:,1:IGPTRAJFLDS,:)
      ENDIF
    ENDIF



!*       6.2   GRID PONT CALCULATIONS FOR JG


  ELSEIF (CDCONF(6:6) == 'G' .OR.&
   &CDCONF(6:6) == 'M' .OR. CDCONF(6:6) == 'N' .OR.&
   &CDCONF(6:6) == 'W' .OR. CDCONF(6:6) == 'X') THEN
    CALL GSTATS(35,0)

    CALL GSTATS(1044,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
     DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO
      GPP(:,:,IBL)=_ZERO_
      IF (CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'W') THEN
        IF (LELAM) THEN
          CALL EJGNRGGAD(.TRUE.,ICEND,GVARGP(IOFF) &
           &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
           &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
           &,GPP(1,MSPT0,IBL)&
           &,GT1(1,IVORT1,IBL),GT1(1,IDIVT1,IBL)&
           &,GT1(1,MTT1,IBL),GT1(1,MQT1,IBL)&
           &,GT1(1,MSPT1,IBL))
        ELSE
          CALL JGNRAD (CDCONF(6:6),ICEND,JKGLO &
           &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
           &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
           &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
           &,GPP(1,MSPT0,IBL)&
           &,GT1(1,IVORT1,IBL),GT1(1,IDIVT1,IBL)&
           &,GT1(1,MTT1,IBL),GT1(1,MQT1,IBL)&
           &,GT1(1,MO3T1,IBL),GT1(1,MSVT1,IBL)&
           &,GT1(1,MSPT1,IBL))
        ENDIF
      ELSEIF (CDCONF(6:6) == 'X') THEN
        IF (LELAM) THEN
          CALL EJGNRGGIAD(.TRUE.,ICEND,GVARGP(IOFF) &
           &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
           &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
           &,GPP(1,MSPT0,IBL)&
           &,GT1(1,IVORT1,IBL),GT1(1,IDIVT1,IBL)&
           &,GT1(1,MTT1,IBL),GT1(1,MQT1,IBL)&
           &,GT1(1,MSPT1,IBL))
        ELSE
          CALL JGNRIAD (ICEND,JKGLO &
           &,GPP(1,MVORT0,IBL),GPP(1,MDIVT0,IBL)&
           &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
           &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
           &,GPP(1,MSPT0,IBL)&
           &,GT1(1,IVORT1,IBL),GT1(1,IDIVT1,IBL)&
           &,GT1(1,MTT1,IBL),GT1(1,MQT1,IBL)&
           &,GT1(1,MO3T1,IBL),GT1(1,MSVT1,IBL)&
           &,GT1(1,MSPT1,IBL))
        ENDIF
      ELSEIF (CDCONF(6:6) == 'M' .OR. CDCONF(6:6) == 'N') THEN
        CALL JBVCOORD_INTERPOLATE_AD &
         &(CDCONF(6:6),ICEND,JKGLO &
         &,GPP(1,MUT0,IBL),GPP(1,MVT0,IBL)&
         &,GPP(1,MTT0,IBL),GPP(1,MQT0,IBL)&
         &,GPP(1,MO3T0,IBL),GPP(1,MSVT0,IBL)&
         &,GPP(1,MSPT0,IBL)&
         &,GT1(1,MUT1,IBL),GT1(1,MVT1,IBL)&
         &,GT1(1,MTT1,IBL),GT1(1,MQT1,IBL)&
         &,GT1(1,MO3T1,IBL),GT1(1,MSVT1,IBL)&
         &,GT1(1,MSPT1,IBL))
      ENDIF
    ENDDO
!$OMP END DO
!$OMP END PARALLEL
    CALL GSTATS(1044,1)
    LLALT0=.TRUE.
  ENDIF
ELSE
  CALL GSTATS(35,0) 
ENDIF
!    -------------------------------------------------------------------
!*       5.    POST-PROCESSING and norm localization
!              -------------------------------------

IF(CDCONF(5:5) == 'L')THEN

  ICSTA=1

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    GPP(:,:,IBL)=_ZERO_
    CALL LCNORGGAD (ICSTA,ICEND &
     &,GELAM(IOFF),GELAT(IOFF),GM(IOFF)&
     &,GPP(1,MUT0,IBL) ,GPP(1,MVT0,IBL) ,GPP(1,MTT0,IBL)&
     &,GPP(1,MQT0,IBL) ,GPP(1,MSPT0,IBL)&
     &,GT1(1,MUT1,IBL) ,GT1(1,MVT1,IBL) ,GT1(1,MTT1,IBL)&
     &,GT1(1,MQT1,IBL) ,GT1(1,MSPT1,IBL))
  ENDDO
  LLALT0 = .TRUE.
ENDIF
!    -------------------------------------------------------------------
!*       4.   ADJOINT MODEL
!             --------------

IF (CDCONF(4:4) /= '0') CALL GP_MODEL_AD(CDCONF,LLALT0)

CALL GSTATS(35,1)
!    -------------------------------------------------------------------
!*       3.   IDENTITY MODEL
!             --------------
IF(CDCONF(3:3) /= '0')THEN
  IF (LIDMODEL .AND. CDCONF(6:6) == 'V') THEN
    GPP(:,1:IGPTRAJFLDS,:) = GPDEPART(:,1:IGPTRAJFLDS,:)
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       8.    DEALLOCATIONS
!              -------------

IF (ALLOCATED(GT1) .AND. .NOT. LOMPDIST) DEALLOCATE(GT1)
IF (ALLOCATED(GT5) .AND. .NOT. LOMPDIST .AND. (NCURRENT_ITER == 0))&
 & DEALLOCATE(GT5)

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE SCAN2MAD
