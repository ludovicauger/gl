SUBROUTINE GP_MODEL(CDCONF)
!****-------------------------------------------------------------------
!**** *GP_MODEL* - Grid-point model
!****-------------------------------------------------------------------
!     Purpose.   Computations in grid-point space 
!     --------   

!**   Interface.
!     ----------
!        *CALL* *GP_MODEL (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------
!                  CPG     - non-lagged part of grid point computations
!                  CPG2    - non-lagged part of grid point computations (2D)
!                  RADDRV  - radiation driver routine
!                  CPGLAG  - lagged part of grid point computations
!                  CPG2LAG - lagged part of grid point computations (2D)
!                  EC_PHYS - ECMWF Physics

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond   *ECMWF*
!
!     Modifications.
!     --------------
!        D.Salmond (15-10-01) FULLIMP mods

!     Modifications.
!     --------------
!     C. Fischer   01-03-06: Merge LAM version into global code
!     K. YESSAD    01-07-06: Update dummy arguments of CALL_SL.
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     R. El Khatib 01-08-07: Pruning options
!     J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys) 
!     K. YESSAD (10-2002): option lwrtcfou=T: allow to store a temporal
!      average of transmission coefficients + cleanings.
!     P.Smolikova 02-09-30 : variable d4 in NH (GPPAUX etc.)
!     R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!     K. YESSAD (04-2003): bug correction for CALL_SL.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
                     &NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,&
                     &NGT0     ,NGT1     ,NGPBLKS  ,NDGENL   ,&
                     &NDGLG    ,NDGSAG   ,NDGENG   ,NDGSAL   ,&
                     &LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
                     &LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMCT0   , ONLY : NSTOP    ,LSLAG     ,NPROC    ,LRETCFOU ,LWRTCFOU ,&
                     &LNHDYN   ,LFULLIMP ,NCONF    ,LELAM ,LPC_OLD , LPC_NOTR
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,NLOENG   ,&
                     &RATATH   ,RATATX   ,NGPTOT   ,NGPTOT_CAP
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,GAW      ,&
                     &GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
                     &GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 ,NSLWIDE 
USE YOERAD   , ONLY : NRADFR
USE YOEPHY   , ONLY : LEPHYS   ,LERADI   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMMP    , ONLY : NSLCORE   ,NASLB1    ,NSLPROCS  ,NSLPAD    ,&
                     &NSLMPBUFSZ,NSLRPT    ,NSLSPT    ,NSLSENDPOS,&
                     &NSLRECVPOS,NSENDPTR  ,NRECVPTR  ,NSLCOMM   ,&
                     &NSLSTA    ,NSLONL    ,NSLOFF    ,NFRSTLOFF ,&
                     &MYFRSTACTLAT         ,MYLSTACTLAT
USE PTRSLB1  , ONLY : RPARSL1   
                     
USE YOMOMPDIST , ONLY : GPP
USE YOMSTOPH , ONLY : RSTOPHU  ,RSTOPHV  ,RSTOPHT  ,RSTOPHQ
USE YOMSEP   , ONLY : NVSEPC, NVSEPL, LFINDVSEP
USE YOMSLPHY , ONLY : LSLPHY
USE YOMLCZ   , ONLY : GPFORCEU ,GPFORCEV ,GPFORCET , GPFORCEQ
USE YOMAUX   , ONLY : GPPAUX,LVDAUX,NFLDSLB2AUX,MSVDAUXT1, &
                     &MFLDSGT1AUX,MSVDAUXT0,MSVDAUXT0L,MSVDAUXT0M
USE PTRGPP   , ONLY : MUT1,MVT1,MSPT1,MTT1,MQT1,MO3T1,MLT1,MIT1&
                     &,MAT1,MSPDT1,MSVDT1,MSVT1,MVVELPP,MTPP&
                     &,MFLDSGT1&
                     &,MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L &
                     &,MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0 &
                     &,MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L &
                     &,MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M &
                     &,MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0  
!     ------------------------------------------------------------------
IMPLICIT NONE

! * INPUT:
CHARACTER*9 CDCONF

!     ------------------------------------------------------------------

! * LOCAL ALLOCATABLE REAL ARRAYS:
!   --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---
REAL_B, ALLOCATABLE :: ZPBUP9(:,:,:),ZPBVP9(:,:,:),ZPBTP9(:,:,:),&
                      &ZPBQP9(:,:,:),ZPBLP9(:,:,:),ZPBIP9(:,:,:),&
                      &ZPBAP9(:,:,:),ZPBO3P9(:,:,:)
!   --- MISCELLANEOUS ---
REAL_B, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL_B, ALLOCATABLE :: ZGPIN(:,:), ZGT1A(:,:)
REAL_B, ALLOCATABLE :: ZGT1AUX(:,:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBL,ICEND,ICENDE,IFLDSGT1A,IFLDSIN,IGL1,IGL2,IMAXFLDS,IAUXFLDS,&
            &IOFF,JKGLO,JROF,IGPCOMP,IDUM

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IVSEPC(NGPBLKS), IVSEPL(NGPBLKS)

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLADNMI,LLDIAB,LLINC,LLRETCFOU,LLWRTCFOU0,LL2D,LLNHSITER

! * LOCAL REAL SCALARS:
REAL_B :: ZZZ

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*       1.    INITIALISATION 
!     ------------------------------------------------------------------

! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LFULLIMP).AND.&
 &((LNHDYN.AND.LPC_OLD).OR.LPC_NOTR).AND.(CDCONF(4:4) == 'S')

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  LL2D = .TRUE.
ELSE
  LL2D = .FALSE.
ENDIF

LLINC = .FALSE.
LLRETCFOU = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E')&
         &.AND.LRETCFOU
LLWRTCFOU0 = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A')&
          &  .AND.(CDCONF(4:4) == 'A')&
          &  .AND.(NSTEP >= 1 .AND. NSTEP <= NSTOP-1).AND.LWRTCFOU


IAUXFLDS=0
IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IMAXFLDS=MAX(NGT0+NFGPUA,MFLDSGT1+NFGPUA,NFLDSLB2,&
              &NGT1+NFGPUA,2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG)
  IF(.NOT.ALLOCATED(GPP)) THEN
    CALL ABOR1('GP_MODEL: GPP NOT ALLOCATED')
  ENDIF
  IF(IMAXFLDS .NE. SIZE(GPP,2)) THEN
    CALL ABOR1('GP_MODEL: GPP WRONG SECOND DIMENSION')
  ENDIF
! Auxiliary fields needed only if d4 in NH
  IF (LVDAUX) THEN
    IAUXFLDS=3*NFLDSLB2AUX
    IF(.NOT.ALLOCATED(GPPAUX)) THEN
      CALL ABOR1('GP_MODEL: GPPAUX NOT ALLOCATED')
    ENDIF
    IF(IAUXFLDS .NE. SIZE(GPPAUX,2)) THEN
      CALL ABOR1('GP_MODEL: GPPAUX WRONG SECOND DIMENSION')
    ENDIF
  ENDIF
ELSE
  IMAXFLDS=1
  IF(.NOT.ALLOCATED(GPP)) THEN
    ALLOCATE (GPP(NPROMA,IMAXFLDS,NGPBLKS))
  ENDIF
  IF (LVDAUX) THEN
    IAUXFLDS=1
    IF(.NOT.ALLOCATED(GPPAUX)) THEN
      ALLOCATE (GPPAUX(NPROMA,IAUXFLDS,NGPBLKS))
    ENDIF
  ENDIF
ENDIF



IGL1 = 1
IGL2 = NDGENL
IFLDSIN = NGT0+NFGPUA
IF (.NOT.ALLOCATED(ZSLBUF1))ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
IF (NSLPAD > 0) ZSLBUF1(:,:)=HUGE(ZZZ)

!     ------------------------------------------------------------------
!*       2.    DYNAMICS
!     ------------------------------------------------------------------

IF (.NOT.LL2D) THEN

  CALL CPG(&
   &CDCONF(4:4),LLRETCFOU,LLWRTCFOU0,IMAXFLDS,IAUXFLDS, &
   &IFLDSIN,IGPCOMP, &
   &GPP,GPPAUX, &
   &ZSLBUF1, &
   &'CPG')

ELSE

  IF (.NOT.ALLOCATED(ZGPIN)) ALLOCATE(ZGPIN(NPROMA,IFLDSIN))
  IF (.NOT.ALLOCATED(ZSLBUF1AUX)) ALLOCATE(ZSLBUF1AUX(NPROMA,NFLDSLB1))
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

!          move data from GPP buffer to aux buffer
    ZGPIN(1:ICEND,1:IFLDSIN)=GPP(1:ICEND,1:IFLDSIN,IBL)

    CALL CPG2(CDCONF(4:4),ICEND,JKGLO &
            &,ZSLBUF1AUX,GPP(1,1,IBL)&
            &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
            &,GOMVRL(IOFF),GOMVRM(IOFF)&
            &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
            &,ZGPIN(1,MUT0)  ,ZGPIN(1,MVT0)&
            &,ZGPIN(1,MUT0L) ,ZGPIN(1,MVT0L)&
            &,ZGPIN(1,MDIVT0),ZGPIN(1,MVORT0)&
            &,ZGPIN(1,MSPT0) ,ZGPIN(1,MSPT0L)&
            &,ZGPIN(1,MSPT0M))

!          move data from blocked form to latitude (NASLB) form
    IF (LSLAG) THEN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
        ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ENDIF
  ENDDO
  IF (ALLOCATED(ZGPIN)) DEALLOCATE(ZGPIN)
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
ENDIF


IF (LSLAG) THEN
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
ENDIF


!     ------------------------------------------------------------------
!*       3.     ECMWF RADIATION
!     ------------------------------------------------------------------

IF (.NOT.LL2D) THEN
  LLDIAB  = (LMPHYS.OR.LEPHYS) .AND. LAGPHY
  LLADNMI = CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'
  IF ( LEPHYS .AND. LAGPHY .AND. LLDIAB .AND. .NOT.LLADNMI .AND. &
     & LERADI .AND. MOD(NSTEP,NRADFR) == 0 .AND. &
     & CDCONF(4:4).NE.'T') THEN
    CALL GSTATS(8,2)
    CALL GSTATS(13,0)
    CALL RADDRV(1,NGPTOT &
              &,IMAXFLDS,NGPBLKS &
              &,GELAM(1),GEMU(1),GESLO(1),GECLO(1),GPP)
    CALL GSTATS(13,1)
    CALL GSTATS(8,3)
  ENDIF
ENDIF

IFLDSGT1A=MFLDSGT1+NFGPUA

!     ------------------------------------------------------------------
!*       4.     SEMI-LAGRANGIAN INTERPOLATION
!     ------------------------------------------------------------------

IF (LSLAG.AND.LSLPHY) THEN
  ALLOCATE (ZPBUP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBVP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBTP9(NPROMA,NFLEVG,NGPBLKS))
  ALLOCATE (ZPBQP9(NPROMA,NFLEVG,NGPBLKS))
  IF(LSPL.OR.LGPL) THEN
    ALLOCATE (ZPBLP9(NPROMA,NFLEVG,NGPBLKS))
  ENDIF
  IF(LSPI.OR.LGPI) THEN
    ALLOCATE (ZPBIP9(NPROMA,NFLEVG,NGPBLKS))
  ENDIF
  IF(LSPA.OR.LGPA) THEN
    ALLOCATE (ZPBAP9(NPROMA,NFLEVG,NGPBLKS))
  ENDIF
  IF(LSPO3.OR.LGPO3) THEN
    ALLOCATE (ZPBO3P9(NPROMA,NFLEVG,NGPBLKS))
  ENDIF
ENDIF

IF (.NOT.LL2D) THEN

  IVSEPC(:) = 0
  IVSEPL(:) = 0

  IF(LSLAG.AND..NOT.LLNHSITER)THEN

!FIELDS: ZSLBUF1 contains PB1 fields to be interpolated (input)
!FIELDS: GPP contains PB2 fields (input and output)
!FIELDS: GPPAUX contains PB2 auxiliary fields for d4 (input and output)


    CALL CALL_SL(CDCONF(4:4),IMAXFLDS,IAUXFLDS,IVSEPC,IVSEPL,ZSLBUF1,GPP,GPPAUX &
               &,ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9,ZPBO3P9,ZPBLP9,ZPBIP9,ZPBAP9 &
               &,'CALL_SL')

    IF(ALLOCATED(ZSLBUF1))DEALLOCATE(ZSLBUF1)

  ENDIF

  CALL GSTATS(8,2)
  CALL GSTATS(10,0)


!     ------------------------------------------------------------------
!*       5.    ECMWF Physics
!     ------------------------------------------------------------------

  IF(LEPHYS.AND.LAGPHY)THEN
CALL GSTATS(1001,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO

!FIELDS: GPP contains PB2 fields (input and output)

      CALL EC_PHYS(NCURRENT_ITER,LNHDYN,CDCONF(4:4)&
                  &,IBL,IGL1,IGL2,ICEND,JKGLO,ICEND &
                  &,GPP(1,1,IBL),GEMU(IOFF)&
                  &,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF),GM(IOFF)&
                  &,OROG(IOFF),GNORDL(IOFF),GNORDM(IOFF)&
                  &,GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)&
                  &,RINDX(IOFF),RINDY(IOFF),GAW(IOFF)&
                  &,RSTOPHU(IOFF),RSTOPHV(IOFF)&
                  &,RSTOPHT(IOFF),RSTOPHQ(IOFF)&
                  &,ZPBUP9(1,1,IBL),ZPBVP9(1,1,IBL)&
                  &,ZPBTP9(1,1,IBL),ZPBQP9(1,1,IBL)&
                  &,ZPBLP9(1,1,IBL),ZPBIP9(1,1,IBL)&
                  &,ZPBAP9(1,1,IBL),ZPBO3P9(1,1,IBL)&
                  &,GPFORCEU(1,1,IBL,0),GPFORCEV(1,1,IBL,0)&
                  &,GPFORCET(1,1,IBL,0),GPFORCEQ(1,1,IBL,0))

    ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1001,1)
  ENDIF


  IF(LSLAG.AND.LSLPHY)THEN
    DEALLOCATE (ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9)
    IF(LSPL.OR.LGPL) THEN
      DEALLOCATE (ZPBLP9)
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      DEALLOCATE (ZPBIP9)
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      DEALLOCATE (ZPBAP9)
    ENDIF
    IF(LSPO3.OR.LGPO3) THEN
      DEALLOCATE (ZPBO3P9)
    ENDIF
  ENDIF

!     ------------------------------------------------------------------
!*       6.    TRANSFER TO PUT1 ARRAYS
!     ------------------------------------------------------------------

CALL GSTATS(1002,0)
!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,ZGT1A,ZGT1AUX,ICENDE)
  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,IFLDSGT1A))
  IF (.NOT.ALLOCATED(ZGT1AUX)) ALLOCATE(ZGT1AUX(NPROMA,MFLDSGT1AUX))
!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(LLNHSITER) THEN
      ZGT1A(:,:) = _ZERO_
      ZGT1AUX(:,:) = _ZERO_
    ENDIF

!FIELDS: GPP contains PB2 fields (input)
!FIELDS: ZGT1A will contain PUT1 etc. (output)
!FIELDS: ZGT1AUX will contain PSVDAUXT1 etc. (output)

    CALL CPGLAG(NCURRENT_ITER,LNHDYN,CDCONF(4:4)&
              &,ICEND,JKGLO,ICENDE &
              &,GPP(1,1,IBL),GPPAUX(1,1,IBL)&
              &,GM(IOFF)&
              &,ZGT1A(1,MUT1) ,ZGT1A(1,MVT1) ,ZGT1A(1,MTT1)&
              &,ZGT1A(1,MQT1) ,ZGT1A(1,MO3T1),ZGT1A(1,MLT1)&
              &,ZGT1A(1,MIT1) ,ZGT1A(1,MSPDT1),ZGT1A(1,MSVDT1)&
	      &,ZGT1AUX(1,MSVDAUXT1)&
              &,ZGT1A(1,MSVT1),ZGT1A(1,MSPT1),ZGT1A(1,MAT1)&
              &,ZGT1A(1,MVVELPP), ZGT1A(1,MTPP))

!FIELDS: GPP gets PUT1 etc. from ZGT1A
    GPP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
    IF(LVDAUX) GPPAUX(1:ICEND,1:MFLDSGT1AUX,IBL)=ZGT1AUX(1:ICEND,1:MFLDSGT1AUX)
  ENDDO
!$OMP END DO
  IF (ALLOCATED(ZGT1A)) DEALLOCATE(ZGT1A)
  IF (ALLOCATED(ZGT1AUX)) DEALLOCATE(ZGT1AUX)
!$OMP END PARALLEL
CALL GSTATS(1002,1)

  CALL GSTATS(10,1)
  CALL GSTATS(8,3)


  IF (LFINDVSEP) THEN
    DO IBL=1,NGPBLKS
      NVSEPC=MAX(NVSEPC,IVSEPC(IBL))
      NVSEPL=MAX(NVSEPL,IVSEPL(IBL))
    ENDDO
  ENDIF

ELSE

  IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,IFLDSGT1A))
  IF (LSLAG) THEN
    IF (NPROC > 1) THEN
      CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
       &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
       &IDUM,IDUM,IDUM,&
       &NFLDSLB1,LLINC,ZSLBUF1)
    ENDIF
    CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
     &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
     &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
     &IDUM,IDUM,IDUM,&
     &NFLDSLB1,ZSLBUF1,RPARSL1)
  ENDIF
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL CPG2LAG(CDCONF(4:4),ICEND,JKGLO &
               &,NASLB1,ZSLBUF1,GPP(1,1,IBL)&
               &,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
               &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)&
               &,GNORDM(IOFF),RCOLON(IOFF)&
               &,RSILON(IOFF),RINDX(IOFF),RINDY(IOFF)&
               &,ZGT1A(1,MUT1),ZGT1A(1,MVT1),ZGT1A(1,MSPT1))
    GPP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
  ENDDO
  IF (ALLOCATED(ZGT1A)) DEALLOCATE(ZGT1A)

ENDIF

IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GP_MODEL
