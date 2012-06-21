SUBROUTINE SAVMINI(KTBMIN,PDIAG,PYBAR,PSBAR,PVAZX,KDPROB,KMUPD,&
  &KILM,KKLM,PSIZE)

!***  *SAVMINI* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves an approximation of the hessian
!     (for preconditioning a subsequent minimisation)
!     and the trajectory.

!**   Interface.
!     *CALL* *SAVMINI(...)* from CVA1

!        Explicit arguments :
!        --------------------
!        KTBMIN : integer reference table for working array for M1QN3
!        PVAZX  : control variable
!        KMUPD  : number of (Y,S) pairs saved
!        PYBAR, PSBAR, PDIAG : work arrays for the approximation of the hessian
!        KDPROB : dimension of the control variable
!        KILM(KKLM) : integer array for N1CG1

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-10-11 F.Rabier    Do not use MIO if not on Cray
!        Modified : 98-01-10 M.Hamrud    Minimisation parallelized
!        Modified 97-05    by R. Randriamampianina 3DVAR ALADIN
!        Modified : 99-04-16 M. Torki    Save informations from N1CG1
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVL   ,NFPASS   ,NPROMA   ,&
            &NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NPROC    ,LCRAYPVP ,LELAM
USE YOMCT1   , ONLY : NTRAJE
USE YOMDPHY  , ONLY : NGPP     ,NVPD
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF   ,LN1CG1
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMIOMI  , ONLY : CFVATRA  ,NFVATRA  ,NBLIODK  ,NMUPD
USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
USE YOMIOS   , ONLY : LTRACEIO ,NIOTRFN
USE YOMSC2   , ONLY : NSLBR
USE YOMVRTL  , ONLY : L131TL
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN,NINTLEN
USE YOM_DISTRIBUTED_VECTORS
USE YOMCAIN  , ONLY : CAIN
USE YEMECAIN , ONLY : ECAIN


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIOGETFB



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDPROB
INTEGER_M :: KMUPD




INTEGER_M :: KTBMIN(5),KKLM,KILM(KKLM)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PYBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PSBAR(KMUPD)
TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PDIAG
TYPE (DISTRIBUTED_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B :: ZBUF1(NBLIODK)
REAL_B,ALLOCATABLE ::  ZBUF2(:)
REAL_B,ALLOCATABLE ::  ZBUF3(:)
REAL_B,ALLOCATABLE ::  ZTBMIN(:)
REAL_B :: ZPA3(NFLSUR,NSPEC2,NS3D)
REAL_B :: ZPA2(NSPEC2,NS2D)
REAL_B :: PSIZE

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, IB, IBLEN, IBUF, IBUFLEN, IBUFS, ICNTV,&
             &IDIMR, IERR, IEXPB, IIOTRAJ, ILEN, IMAXRECS, &
             &INUMB, IOMASTER, IPACK, IREC, IRET, ISTA, &
             &ISTEP, IUSERS, IVATR, IWRDS, IZBUFF, J, JLEV, &
             &JNM, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINDEX


INTERFACE
#include "emptb.h"
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

IF(.NOT.LNMIRQ) THEN
  ISTEP=NSTART
ELSE
  ISTEP=NSTART-NITNMI
ENDIF
IF(ISTEP >= 0) THEN
  WRITE(CLTIME,'(''+'',I7.7)') ISTEP
ELSE
  WRITE(CLTIME,'(''-'',I7.7)') -ISTEP
ENDIF
WRITE(CLUPTRA,'(I2.2)') NUPTRA

I1=INDEX(CFVWRK,' ')-1
IF(LTRREF) THEN
  CLFN=CFVWRK(1:I1)//'/tref'//CLTIME
ELSEIF(NCONF == 131) THEN
  CLFN=CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
ELSE
  CLFN=CFVWRK(1:I1)//'/traj'//CLTIME
ENDIF
WRITE(NULOUT,'(''    CLFN IN SAVMINI : '',A)')   CLFN

IF(LCRAYPVP) THEN
!     ------------------------------------------------------------------

!*    1.  SAVE THE REFERENCE TABLE (MINIMISATION).
!     -------------------------------------------

  REWIND(NULUSR3)
  WRITE (NULUSR3) KTBMIN


!     --------------------------------------------------------------------

!*    2.  OPEN MIO-WORK FILE (MINIMISATION).
!     ----------------------------------

  IMAXRECS=NMUPD+1
  IUSERS=1
  LLINDEX=.TRUE.
  CALL MIOOPEN(CFVATRA,NFVATRA,'RAW',IMAXRECS,IUSERS,LTRACEIO,LLINDEX)

!     --------------------------------------------------

!*    3.  PREPARE MIO BUFFERS (MINIMISATION). .
!     --------------------------------------


  IMAXRECS=NMUPD+1
  IREC=IMAXRECS
  IBUFS=1

!     --------------------------------------------------

!*    4.  WRITE THE DIAGONAL OF THE HESSIAN (Dk) USING MIO.
!     -----------------------------------------------------

  ZBUF1(1:KDPROB)=PDIAG%LOCAL(:)
  CALL MIOBUFR(NFVATRA,IBUFS,ZBUF1,ZBUF1,NBLIODK)
  CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)
  IBUF=MIOGETFB(NFVATRA,IREC)
  IBUF=0
  CALL MIOWRITE(NFVATRA,IREC,NBLIODK,IBUF,'WAIT')

!     --------------------------------------------------------------------

!*    5.  CLOSE MIO-WORK FILE (MINIMISATION).
!     -----------------------------------

  CALL MIOCLOSE(NFVATRA,'KEEP')


!     --------------------------------------------------------------------

!*    6.  GET THE FULL MIO-WORK FILE(TRAJECTORY).
!     ---------------------------------------

  IF(NTRAJE == 0) GOTO 800

!*    6.1 PREPARE THE FILE.

  IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+&
   &(NSLBR-NDGSA+1)*NPROMA*(NGPP+NVPD)-1)/512+1)*512
  ALLOCATE(ZBUF2(IBLEN))
  ALLOCATE(ZBUF3(IBLEN))
  IMAXRECS=NSTOP-NSTART+NITNMI+2
  INUMB=1
  IZBUFF=0
  IBUFLEN=0
  CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
  CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)


  IF (.NOT.L131TL) THEN


!*          6.2   READ TRAJECTORY (FINAL ONE)

    IREC=NSTART+NITNMI+1
    IB=LOC(ZBUF2)
    ILEN=0
    CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')

!*          6.3   READ TRAJECTORY (REF ONE)

    IREC=IMAXRECS
    IB=LOC(ZBUF3)
    ILEN=0
    CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')
    CALL MIOCLOSE(NIOTRFN,'KEEP')

!*       COMPUTE FINAL INCREMENT


    IPACK=NPCKFTR
    IEXPB=NEXPBTR
    ISTA=1
    IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
    CALL EMPTB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
    IWRDS=NS2D*NSPEC2
    CALL EMPTB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

    ISTA=1
    IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
    CALL EMPTB(IWRDS,ZPA3,ZBUF3,IBLEN,ISTA,IPACK,IEXPB)
    IWRDS=NS2D*NSPEC2
    CALL EMPTB(IWRDS,ZPA2,ZBUF3,IBLEN,ISTA,IPACK,IEXPB)

!*       MAKE THE DIFFERENCE

    DO JVAR=1,NS3D-NFPASS
      DO JLEV=1,NFLEVL
        DO JNM=1,NSPEC2
          ZPA3(JLEV,JNM,JVAR)=SPA3(JLEV,JNM,JVAR)-ZPA3(JLEV,JNM,JVAR)
        ENDDO
      ENDDO
    ENDDO

    DO JVAR=1,NS2D
      DO JNM=1,NSPEC2
        ZPA2(JNM,JVAR)=SPA2(JNM,JVAR)-ZPA2(JNM,JVAR)
      ENDDO
    ENDDO

!*       FILL ZBUF3 BACK

    IPACK=NPCKFTR
    IEXPB=NEXPBTR
    ISTA=1
    IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
    CALL FILLB(IWRDS,ZPA3,ZBUF3,IBLEN,ISTA,IPACK,IEXPB)
    IWRDS=NS2D*NSPEC2
    CALL FILLB(IWRDS,ZPA2,ZBUF3,IBLEN,ISTA,IPACK,IEXPB)

  ELSE

!*       6.8   READ INCREMENTS

    IREC=IMAXRECS
    IB=LOC(ZBUF3)
    ILEN=0
    CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')
    CALL MIOCLOSE(NIOTRFN,'KEEP')

  ENDIF

!     --------------------------------------------------------------------

!*    7.  OPEN MIO-WORK FILE (TRAJECTORY AND CONTROL VARIABLE).
!     -----------------------------------------------------


!*       7.2   OPEN FILE

  IMAXRECS=2
  IUSERS  =1
  CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
  INUMB=1
  IZBUFF=0
  IBUFLEN=0
  CALL MIOBUFR(IIOTRAJ,INUMB,IZBUFF,IZBUFF,IBUFLEN)
  CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!*       7.3   WRITE TRAJECTORY
!              ----------------

  IREC=1
  IF(.NOT.L131TL) THEN
    ILEN=ISTA-1
    ILEN=((ILEN-1)/512+1)*512
  ENDIF
  CALL MIOWRITE(IIOTRAJ,IREC,ILEN,IB,'WAIT')


!*    GET THE CONTROL VARIABLE AND REFILL ZBUF2

  CALL CHAVAR
  IF (LELAM) THEN
    CALL ECAIN(PVAZX)
  ELSE
    CALL CAIN(PVAZX)
  ENDIF

  IPACK=NPCKFTR
  IEXPB=NEXPBTR
  ISTA=1
  IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
  CALL FILLB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
  IWRDS=NS2D*NSPEC2
  CALL FILLB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

  IB=LOC(ZBUF2)
  IREC=2
  ILEN=ISTA-1
  ILEN=((ILEN-1)/512+1)*512
  CALL MIOWRITE(IIOTRAJ,IREC,ILEN,IB,'WAIT')
  CALL MIOCLOSE(IIOTRAJ,'KEEP')
  DEALLOCATE(ZBUF2)
  DEALLOCATE(ZBUF3)

!     ------------------------------------------------------------------

!*    8. DO NOTHING IF NTRAJE=0
  800 CONTINUE
ELSE
!     --------------------------------------------------

!*    9.  WRITE THE DIAGONAL OF THE HESSIAN (Dk) AND TBMIN.
!     -----------------------------------------------------
  IOMASTER=MIN(1,NPROC)
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBOPEN(IVATR,CFVATRA,'W',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBOPEN FAILED on '',A)') CFVATRA
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVMINI: PBOPEN FAILED')
    ENDIF
    IF (LN1CG1) THEN
      ALLOCATE(ZTBMIN(KKLM+3))
      ZTBMIN(1)=KKLM
      ZTBMIN(2:KKLM+1)=KILM(:)
      ZTBMIN(KKLM+2)=KDPROB
      ZTBMIN(KKLM+3)=PSIZE
      ILEN=(KKLM+3)*NREALEN
    ELSE
      ALLOCATE(ZTBMIN(5))
      ZTBMIN(:)=KTBMIN(:)
      ILEN=5*NREALEN
    ENDIF
    CALL PBWRITE(IVATR,ZTBMIN,ILEN,IERR)
    DEALLOCATE(ZTBMIN)
    IF(IERR < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CFVATRA
      WRITE(NULOUT,'(''              IERR='',I10)') IERR
      CALL ABOR1('SAVMINI: PBWRITE FAILED')
    ENDIF
    ALLOCATE(ZBUF2(KDPROB))
    IDIMR=KDPROB*NREALEN
    IF (.NOT.LN1CG1) THEN
      CALL GATHER_VECTOR(PDIAG,PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVMINI: PBWRITE FAILED')
      ENDIF
    ENDIF
    DO J=1,KMUPD
      CALL GATHER_VECTOR(PYBAR(J),PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVMINI: PBWRITE FAILED')
      ENDIF
      CALL GATHER_VECTOR(PSBAR(J),PVEC=ZBUF2)
      CALL PBWRITE(IVATR,ZBUF2,IDIMR,IERR)
      IF(IERR < 0) THEN
        WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CFVATRA
        WRITE(NULOUT,'(''              IERR='',I10)') IERR
        CALL ABOR1('SAVMINI: PBWRITE FAILED')
      ENDIF
    ENDDO
    IRET=0
    CALL PBCLOSE(IVATR,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBCLOSE FAILED on '',A20)') CLFN
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVMINI: PBCLOSE FAILED')
    ENDIF
  ELSE
    IF (.NOT.LN1CG1) THEN
      CALL GATHER_VECTOR(PDIAG)
    ENDIF
    DO J=1,KMUPD
      CALL GATHER_VECTOR(PYBAR(J))
      CALL GATHER_VECTOR(PSBAR(J))
    ENDDO
  ENDIF


!     --------------------------------------------------

!*    10.  WRITE THE CONTROL VARIABLE
!     -------------------------------
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBOPEN(ICNTV,CLFN,'W',IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBOPEN FAILED on '',A)') CLFN
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVMINI: PBOPEN FAILED')
    ENDIF
    CALL GATHER_VECTOR(PVAZX,PVEC=ZBUF2)
    IDIMR=KDPROB*NREALEN
    CALL PBWRITE(ICNTV,ZBUF2,IDIMR,IRET)
    IF(IRET < 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CLFN
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVMINI: PBWRITE FAILED')
    ENDIF
    IRET=0
    CALL PBCLOSE(ICNTV,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> Sub SAVMINI:PBCLOSE FAILED on '',A20)') CLFN
      WRITE(NULOUT,'(''              IRET='',I10)') IRET
      CALL ABOR1('SAVMINI: PBCLOSE FAILED')
    ENDIF
    DEALLOCATE(ZBUF2)
  ELSE

    CALL GATHER_VECTOR(PVAZX)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SAVMINI
