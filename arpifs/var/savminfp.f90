      SUBROUTINE SAVMINFP(KTBMIN,PVATRA,PVAZX,KMTRA,KDPROB)

!***  *SAVMINFP* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves files for a possible new reuse of the hessian
!     for a subsequent minimisation. It also save the pertubation and
!     the control variable for possible reuse in the incremental.

!**   Interface.
!     *CALL* *SAVMINFP(...)* from CVA1

!        Explicit arguments :
!        --------------------
!        KTBMIN : integer reference table for working array
!        PVATRA : actual working array
!        KMTRA  : dimension of PVATRA
!        KDPROB : dimension of the control variable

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
!        Original : 95-10-24
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFPASS   ,NPROMA   ,NFLSUR   ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LALLOPR
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMDPHY  , ONLY : NGPP     ,NVPD
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
      USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMIOMI  , ONLY : CFVATRA  ,NFVATRA  ,NBLIODK  ,NMUPD
      USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
      USE YOMIOS   , ONLY : LTRACEIO ,NIOTRFN
      USE YOMSC2   , ONLY : NSLBR
      USE YOMVFP   , ONLY : LREFFP   ,LANAFP
      USE YOMVRTL  , ONLY : L131TL
      USE YOMCAIN  , ONLY : CAIN

      IMPLICIT LOGICAL(L)


      INTEGER KTBMIN(5)
      REAL PVATRA(KMTRA)
      REAL PVAZX(KDPROB)
      CHARACTER CLTIME*8
      CHARACTER CLUPTRA*2
      CHARACTER CLFN*128
      REAL ZBUF1(NBLIODK)
      REAL ZBUF2(((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+
     &           (NSLBR-NDGSA+1)*NPROMA*(NGPP+NVPD)-1)/512+1)*512)
      REAL,ALLOCATABLE :: ZPA3(:,:,:)
      REAL,ALLOCATABLE :: ZPA2(:,:)
      INTEGER LOC

      INTERFACE
#include "emptb.h"
#include "fillb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

      IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+
     &           (NSLBR-NDGSA+1)*NPROMA*(NGPP+NVPD)-1)/512+1)*512
!     ------------------------------------------------------------------

!*    1.  SAVE THE REFERENCE TABLE (MINIMISATION).
!     -------------------------------------------

      REWIND(NULUSR3)
      WRITE (NULUSR3) KTBMIN

      IF(NCONF.EQ.131.OR.NCONF.EQ.101.OR.NCONF.EQ.151) THEN

!     --------------------------------------------------------------------

!*    2.  OPEN WORK FILE (MINIMISATION).
!     ----------------------------------

        IMAXRECS=NMUPD+1
        IUSERS=1
        LLINDEX=.TRUE.
        CALL MIOOPEN(CFVATRA,NFVATRA,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,LLINDEX)

!     --------------------------------------------------

!*    3.  PREPARE IO BUFFERS (MINIMISATION). .
!     --------------------------------------


        IMAXRECS=NMUPD+1
        IREC=IMAXRECS
        IBUFS=1
        CALL MIOBUFR(NFVATRA,IBUFS,ZBUF1,ZBUF1
     &   ,NBLIODK)
        CALL MIOSREC(NFVATRA,-1,0,IMAXRECS,0,0)

!     --------------------------------------------------

!*    4.  WRITE THE DIAGONAL OF THE HESSIAN (Dk).
!     ------------------------------------------

        IBUF=MIOGETFB(NFVATRA,IREC)
        IBUF=0
        DO J=1,KDPROB
          ZBUF1(J)=PVATRA(J)
        ENDDO
        CALL MIOWRITE(NFVATRA,IREC,NBLIODK,IBUF,'WAIT')

!     --------------------------------------------------------------------

!*    5.  CLOSE WORK FILE (MINIMISATION).
!     -----------------------------------

        CALL MIOCLOSE(NFVATRA,'KEEP')

      ENDIF

!     --------------------------------------------------------------------

!*    6.  GET THE FULL WORK FILE(TRAJECTORY).
!     ---------------------------------------

      IF(NTRAJE.EQ.0) GOTO 800

!*    6.1 PREPARE THE FILE.

      IMAXRECS=NSTOP-NSTART+NITNMI+2
      INUMB=1
      IZBUFF=0
      IBUFLEN=0
      CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
      CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)


      IF (.NOT.L131TL) THEN


!*          6.2   READ TRAJECTORY (FINAL ONE) AND SAVE SPA3

        IREC=NSTART+NITNMI+1
        IB=LOC(ZBUF2)
        ILEN=0
        CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')

        IPACK=NPCKFTR
        IEXPB=NEXPBTR
        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL EMPTB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL EMPTB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

        CALL WRSPBUF(SPA3,SPA2,1)

!*          6.3   READ TRAJECTORY (REF ONE) AND FILL SPA3

        IREC=IMAXRECS
        IB=LOC(ZBUF2)
        ILEN=0
        CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')
        CALL MIOCLOSE(NIOTRFN,'KEEP')

        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL EMPTB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL EMPTB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

!*       POST-PROCESS THE REF. TRAJECTORY (BACKGROUND)

        LREFFP=.TRUE.
        CALL ARCHFP
        LREFFP=.FALSE. 

!*       POST-PROCESS THE FINAL TRAJECTORY (ANALYSIS)

        CALL RDSPBUF(SPA3,SPA2,1)
        LANAFP=.TRUE.
        CALL ARCHFP
        LANAFP=.FALSE.

      ELSE 

!*       6.8   READ TRAJECTORY (REF ONE) AND FILL SPA3

        IREC=NSTART+NITNMI+1
        IB=LOC(ZBUF2)
        ILEN=0
        CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')

        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL EMPTB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL EMPTB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

        CALL WRSPBUF(SPA3,SPA2,1)
        LREFFP=.TRUE.
        CALL ARCHFP
        LREFFP=.FALSE.

!*       6.9 READ PERTURBATION AND BUILD FINAL TRAJECTORY.

        IREC=IMAXRECS
        IB=LOC(ZBUF2)
        ILEN=0
        CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')
        CALL MIOCLOSE(NIOTRFN,'KEEP')
        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL EMPTB(IWRDS,SPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL EMPTB(IWRDS,SPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)

        ALLOCATE(ZPA3(NFLSUR,NSPEC2,NS3D))
        ALLOCATE(ZPA2(NSPEC2,NS2D))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZPA3     ',SIZE(ZPA3),SHAPE(ZPA3)
          WRITE(NULOUT,9990) 'ZPA2     ',SIZE(ZPA2),SHAPE(ZPA2)
        ENDIF
        CALL RDSPBUF(ZPA3,ZPA2,1)

!*       ADD PERTURBATION TO THE BACKGROUND 

        DO JVAR=1,NS3D-NFPASS
          DO JLEV=1,NFLSUR
            DO JNM=1,NSPEC2
              SPA3(JLEV,JNM,JVAR)=SPA3(JLEV,JNM,JVAR)+ZPA3(JLEV,JNM,
     &         JVAR)
            ENDDO
          ENDDO
        ENDDO

        DO JVAR=1,NS2D
          DO JNM=1,NSPEC2
            SPA2(JNM,JVAR)=SPA2(JNM,JVAR)+ZPA2(JNM,JVAR)
          ENDDO
        ENDDO

        IF(ALLOCATED(ZPA3)) THEN
          DEALLOCATE(ZPA3)
          IF (LALLOPR) WRITE(NULOUT,9991) 'ZPA3     '
        ENDIF
        IF(ALLOCATED(ZPA2)) THEN
          DEALLOCATE(ZPA2)
          IF (LALLOPR) WRITE(NULOUT,9991) 'ZPA2     '
        ENDIF

        LANAFP=.TRUE.
        CALL ARCHFP
        LANAFP=.FALSE.

      ENDIF

!     --------------------------------------------------------------------

!*    7.  OPEN WORK FILE (FOR THE CONTROL VARIABLE).
!     -----------------------------------------------------


!*       7.1   FIND TIME STAMP

      IF(.NOT.LNMIRQ) THEN
        ISTEP=NSTART
      ELSE
        ISTEP=NSTART-NITNMI
      ENDIF
      IF(ISTEP.GE.0) THEN
        WRITE(CLTIME,'(''+'',I7.7)') ISTEP
      ELSE
        WRITE(CLTIME,'(''-'',I7.7)') -ISTEP
      ENDIF
      WRITE(CLUPTRA,'(I2.2)') NUPTRA

!*       7.2   OPEN FILE

      IMAXRECS=2
      IUSERS  =1
      I1=INDEX(CFVWRK,' ')-1
      IF(LTRREF) THEN
        CLFN=CFVWRK(1:I1)//'/tref'//CLTIME
      ELSEIF(NCONF.EQ.131) THEN
        CLFN=CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
      ELSE
        CLFN=CFVWRK(1:I1)//'/traj'//CLTIME
      ENDIF
      WRITE(NULOUT,'(''    CLFN IN SAVMINFP : '',A)')   CLFN
      CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,
     &                LTRACEIO,.TRUE.)
      INUMB=1
      IZBUFF=0
      IBUFLEN=0
      CALL MIOBUFR(IIOTRAJ,INUMB,IZBUFF,IZBUFF,IBUFLEN)
      CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!*       7.3   WRITE CONTROL VARIABLE.
!              -----------------------


!*    GET THE CONTROL VARIABLE AND FILL ZBUF2

      CALL CHAVAR
      CALL CAIN (PVAZX)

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

!     ------------------------------------------------------------------

!*    8. DO NOTHING IF NTRAJE=0
 800  CONTINUE

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SAVMINFP
