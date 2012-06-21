      SUBROUTINE RDTTL(CDCONF)

!**** *RDTTL*  - reads in the TL trajectory of the model

!     Purpose.
!     --------
!     Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *RDTTL(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state varaibles of the model
!        --------------------

!     Method.
!     -------
!        See RDTRA documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-23
!        Modified : 94-03-22 J.-N Thepaut Initialization of increments
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-11-21 F. Rabier  - Possibility of LGPQ=T in traj.
!        Modified : 96-02-19 M. Fisher  - Handle case NTLMAX.ne.NSMAX.
!        Modified : 95-12-12 P. Unden - Limit GP q to 0-1 rel humidity
!        Modified : 96-02-02 L.Isaksen  Message passing option added
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LALLOPR
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NFLEVL   ,NFPASS   ,NFLSUR   ,NSEFRE   ,
     &            NSPEC2   ,NS3D     ,NS2D     ,LGPQ
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSP     ,SPOR
      USE YOMVAR   , ONLY : NSIM4D   ,NUPTRA   ,LTRREF
      USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
      USE YOMIOS   , ONLY : LTRACEIO
      USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G
      USE YOMLAP   , ONLY : NATLM0   ,NSPINDX

      IMPLICIT LOGICAL(L)
      CHARACTER CDCONF*1
      CHARACTER CLTIME*8
      CHARACTER CLUPTRA*2
      CHARACTER CLFN*128
      REAL ZBUF((((NS3D+1)*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G-1)/512+1)*512)
      REAL ZPA3(NFLSUR,NTLPEC2G,NS3D+1)
      REAL ZPA2(NTLPEC2G,NS2D)
      REAL ZFTDAT(NSPEC2)
      REAL,ALLOCATABLE :: ZZPA3(:,:,:)
      REAL,ALLOCATABLE :: ZZPA2(:,:)
      INTEGER, ALLOCATABLE :: ITLPINDX(:)
      INTEGER LOC

      INTERFACE
#include "emptb.h"
      END INTERFACE

      LLUPTRA=NCONF.EQ.131.AND.NSIM4D.EQ.0

!     ------------------------------------------------------------------
!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

      IF(LGPQ) THEN
        IX3D=NS3D+1
      ELSE
        IX3D=NS3D
      ENDIF
      IBLEN=((IX3D*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G-1)/512+1)*512

!     ------------------------------------------------------------------

!*    1.    OPEN TRAJECTORY FILE.
!           ---------------------

!*    1.1   FIND TIME STAMP

      IF(NSTEP.GE.0) THEN
        WRITE(CLTIME,'(''+'',I7.7)') NSTEP
      ELSE
        WRITE(CLTIME,'(''-'',I7.7)') -NSTEP
      ENDIF
      WRITE(CLUPTRA,'(I2.2)') NUPTRA-1

!*    1.2   OPEN FILE

      IF(LOBSC1) THEN
        IMAXRECS = 2
      ELSE
        IMAXRECS = 1
      ENDIF
      IUSERS = 1
      I1 = INDEX(CFVWRK,' ')-1
      IF(LTRREF) THEN
        CLFN = CFVWRK(1:I1)//'/tref'//CLTIME
      ELSEIF(LOBSC1)THEN
        CLFN = CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
      ELSEIF(LLUPTRA)THEN
        CLFN = CFVWRK(1:I1)//'/trhires'//CLTIME
      ELSE
        CLFN = CFVWRK(1:I1)//'/traj'//CLTIME
      ENDIF
      WRITE(NULOUT,'(''    CLFN IN RDTTL : '',A)')   CLFN
      CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,
     &                LTRACEIO,.TRUE.)
      INUMB   = 1
      IBBUFF  = 0
      IBUFLEN = 0
      CALL MIOBUFR(IIOTRAJ,INUMB,IBBUFF,IBBUFF,IBUFLEN)
      CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*    2.    READ TRAJECTORY
!           ---------------

      IBBUF = LOC(ZBUF)
      IREC  = 1
      ILEN  = 0
      CALL MIOREAD(IIOTRAJ,IREC,ILEN,IBBUF,'WAIT')
      IF(ILEN.GT.IBLEN) THEN
        WRITE(NULOUT,'(A,I8,A,I8)') ' RDTTL : BUFFER TO SMALL, ILEN= '
     &   ,ILEN,' IBLEN= ',IBLEN
        CALL ABOR1('RDTTL: ABOR1 CALLED')
      ENDIF
      CALL MIOCLOSE(IIOTRAJ,'KEEP')

!     ------------------------------------------------------------------

!*    3.    COPY AND UNPACK SPECTRAL DATA
!           -----------------------------

      IPACK = NPCKFTR
      IEXPB = NEXPBTR
      ISTA  = 1
      IWRDS = (IX3D-NFPASS)*NTLPEC2G*NFLSUR
      CALL EMPTB(IWRDS,ZPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
      IWRDS = NS2D*NTLPEC2G
      CALL EMPTB(IWRDS,ZPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

!     ------------------------------------------------------------------

!*    4.   APPLY PSEUDO-INVERSE OPERATOR (AT THE MOMENT
!             NNMITL ONLY) TO THE INCREMENTS.
!          ------------------------------------------

!*    4.1 SAVE THE OLD SPECTRAL ARRAY.

      CALL WRSPBUF(SPA3,SPA2,1)

!*    4.2 TREAT INCREMENTS.

      IF(LOBSC1) THEN
        CALL PSINC(ZPA3,ZPA2)
      ENDIF

!     ------------------------------------------------------------------

!*    5.1   IN THE MINIMIZATION JOB: PAD OR TRUNCATE THE TRAJECTORY TO
!           THE REQUIRED RESOLUTION.

      IF (NCONF/100 .EQ. 1) THEN
        ALLOCATE (ITLPINDX(NTLEFRE))
        IF (LALLOPR) WRITE(NULOUT,9990) 'ITLPINDX ',SIZE(ITLPINDX),
     &   SHAPE(ITLPINDX)

        I=0
        DO JN=0,NTLMAX
          DO JM=-JN,JN
            I=I+1
            IF (JM.LT.0) THEN
              ITLPINDX(I)=NATLM0(ABS(JM))+(JN-ABS(JM))*2+1
            ELSE
              ITLPINDX(I)=NATLM0(JM)+(JN-JM)*2
            ENDIF
          ENDDO
        ENDDO

        DO JVAR=1,NS3D-NFPASS
          DO JLEV=1,NFLEVL
            DO JNM=1,NSEFRE
              INM=NSPINDX(JNM)
              IF (JNM.LE.NTLEFRE) THEN
                ITL=ITLPINDX(JNM)
                SPA3(JLEV,INM,JVAR) = ZPA3(JLEV,ITL,JVAR)
              ELSE
                SPA3(JLEV,INM,JVAR) = 0.
              ENDIF
            ENDDO
          ENDDO
        ENDDO

        DO JVAR=1,NS2D
          DO JNM=1,NSEFRE
            INM=NSPINDX(JNM)
            IF (JNM.LE.NTLEFRE) THEN
              ITL=ITLPINDX(JNM)
              SPA2(INM,JVAR) = ZPA2(ITL,JVAR)
            ELSE
              SPA2(INM,JVAR) = 0.
            ENDIF
          ENDDO
        ENDDO

        DEALLOCATE(ITLPINDX)
        IF (LALLOPR) WRITE(NULOUT,9991) 'ITLPINDX '

!*    5.2   IN THE TRAJECTORY JOB AND LOBSC1: ADD THE FULL SPECTRUM

      ELSEIF(LOBSC1) THEN

        ALLOCATE(ZZPA3(NFLSUR,NSPEC2,NS3D))
        ALLOCATE(ZZPA2(NSPEC2,NS2D))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 'ZZPA3    ',SIZE(ZZPA3),SHAPE(ZZPA3)
          WRITE(NULOUT,9990) 'ZZPA2    ',SIZE(ZZPA2),SHAPE(ZZPA2)
        ENDIF

        CALL RDSPBUF(ZZPA3,ZZPA2,1)

        DO JVAR=1,NS3D-NFPASS
          DO JLEV=1,NFLEVL
            DO JNM=1,NSPEC2
              SPA3(JLEV,JNM,JVAR) = SPA3(JLEV,JNM,JVAR)
     &         +ZZPA3(JLEV,JNM,JVAR)
            ENDDO
          ENDDO
        ENDDO

        DO JVAR=1,NS2D
          DO JNM=1,NSPEC2
            SPA2(JNM,JVAR) = SPA2(JNM,JVAR)+ZZPA2(JNM,JVAR)
          ENDDO
        ENDDO

        DEALLOCATE(ZZPA3)
        DEALLOCATE(ZZPA2)
        IF (LALLOPR) THEN
          WRITE(NULOUT,9991) 'ZZPA3    '
          WRITE(NULOUT,9991) 'ZZPA2    '
        ENDIF

!*    5.3   IN THE TRAJECTORY JOB, BUT NOT LOBSC1: COPY FULL SPECTRUM

      ELSE
        DO JVAR=1,NS3D-NFPASS
          DO JLEV=1,NFLEVL
            DO JNM=1,NSPEC2
              SPA3(JLEV,JNM,JVAR) = ZPA3(JLEV,JNM,JVAR)
            ENDDO
          ENDDO
        ENDDO

        DO JVAR=1,NS2D
          DO JNM=1,NSPEC2
            SPA2(JNM,JVAR) = ZPA2(JNM,JVAR)
          ENDDO
        ENDDO
      ENDIF

!*    5.4   LIMIT HUMIDTY

      IF(LOBSC1) THEN
        DO JLEV=1,NFLEVL
          ZFTDAT(:)=SPT(JLEV,:)
          CALL SUGPQLIMSM(ZFTDAT,SPSP,JLEV)
        ENDDO
      ENDIF


      IF (LLUPTRA)  THEN
        CALL SUOROG(SPOR,.FALSE.)
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDTTL
