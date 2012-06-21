      SUBROUTINE WRTTL(CDCONF)

!**** *WRTTL*  - writes out the TL trajectory of the model

!     Purpose.
!     --------
!     Writes out the trajectory (low resolution)

!**   Interface.
!     ----------
!        *CALL* *WRTTL(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state varaibles of the model
!        --------------------

!     Method.
!     -------
!        See WRTRA documentation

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
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-11-16 F. Rabier  - Possibility of LGPQ=T in traj.
!        Modified : 96-02-20 L. Isaksen - Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTOP    ,LSPRT    ,LOBSC1   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NFLEVL   ,NFPASS   ,NFLSUR   ,NSEFRE   ,
     &            NSPEC2   ,NS3D     ,NS2D     ,LGPQ
      USE YOMDYN   , ONLY : TSTEP
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NATLM0   ,NSPINDX
      USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
      USE YOMIOS   , ONLY : LTRACEIO
      USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G

      IMPLICIT LOGICAL(L)
      CHARACTER CDCONF*1
      CHARACTER CLTIME*8
      CHARACTER CLFN*128
      REAL ZBUF((((NS3D+1)*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G-1)/512+1)*512)
      REAL ZPA3(NFLSUR,NTLPEC2G,NS3D+1)
      REAL ZPA2(NTLPEC2G,NS2D)
      REAL ZFPDAT(NSPEC2)
      INTEGER ITLPINDX(NTLEFRE),ISPZERO(0:NTLMAX)
      INTEGER LOC

      INTERFACE
#include "fillb.h"
      END INTERFACE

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

!*       0.2   CHECK IF WE ARE IN FGAT.
!              ------------------------

      LLFGAT=LOBSC1.AND.NINT(REAL(NSTOP)*TSTEP/60.).EQ.360
     &             .AND.NINT(REAL(NSTEP)*TSTEP/60.).EQ.180


!     ------------------------------------------------------------------

!*       1.    OPEN TRAJECTORY FILE.
!              ---------------------

!*       1.1   FIND TIME STAMP

      IF(LLFGAT) THEN
        IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
        WRITE(CLTIME,'(''+'',I7.7)') IINC
      ELSE
        IF(NSTEP.GE.0) THEN
          WRITE(CLTIME,'(''+'',I7.7)') NSTEP
        ELSE
          WRITE(CLTIME,'(''-'',I7.7)') -NSTEP
        ENDIF
      ENDIF

!*       1.2   OPEN FILE

      IMAXRECS=1
      IUSERS  =1
      I1=INDEX(CFVWRK,' ')-1
      CLFN=CFVWRK(1:I1)//'/trhires'//CLTIME
      WRITE(NULOUT,'(''    CLFN IN WRTTL : '',A)')   CLFN
      CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,
     &                LTRACEIO,.TRUE.)
      INUMB=1
      IZBUFF=0
      IBUFLEN=0
      CALL MIOBUFR(IIOTRAJ,INUMB,IZBUFF,IZBUFF,IBUFLEN)
      CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       2.    COPY FROM CURRENT SPECTRAL ARRAYS (AND GPQ)
!              -------------------------------------------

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
      DO JN=0,NTLMAX
        ISPZERO(JN)=NATLM0(0)+JN*2+1
      ENDDO  


!*       2.1  COPY FROM CURRENT SPECTRAL ARRAYS 

! If array contains TV, transform it to T before writing it out

      IF(LSPRT) THEN
        IF( LMESSP )THEN
          CALL SPECRTDM(1)
        ELSE
          CALL SPECRTSM(1)
        ENDIF
      ENDIF

      DO JVAR=1,NS3D-NFPASS
        DO JLEV=1,NFLEVL
          DO JNM=1,NTLEFRE
            ITL=ITLPINDX(JNM)
            IF (JNM.LE.NSEFRE) THEN
              INM=NSPINDX(JNM)
              ZPA3(JLEV,ITL,JVAR)=SPA3(JLEV,INM,JVAR)
            ELSE
              ZPA3(JLEV,ITL,JVAR)=0.
            ENDIF
          ENDDO
          DO JN=0,NTLMAX
            ZPA3(JLEV,ISPZERO(JN),JVAR)=0.0
          ENDDO  
        ENDDO
      ENDDO


! If array  now contains T, transform it back to TV  

      IF(LSPRT) THEN
        IF( LMESSP )THEN
          CALL SPECRTDM(0)
        ELSE
          CALL SPECRTSM(0)
        ENDIF
      ENDIF

      DO JVAR=1,NS2D
        DO JNM=1,NTLEFRE
          ITL=ITLPINDX(JNM)
          IF (JNM.LE.NSEFRE) THEN
            INM=NSPINDX(JNM)
            ZPA2(ITL,JVAR)=SPA2(INM,JVAR)
          ELSE
            ZPA2(ITL,JVAR)=0.
          ENDIF
        ENDDO
        DO JN=0,NTLMAX
          ZPA2(ISPZERO(JN),JVAR)=0.0
        ENDDO  
      ENDDO


!*       2.2  COPY FROM  GPQ

      IF (LGPQ) THEN
        IVAR=NS3D+1
        DO JLEV=1,NFLEVL
          CALL SUGPSPG(ZFPDAT,JLEV)
          DO JNM=1,NTLEFRE
            ITL=ITLPINDX(JNM)
            IF (JNM.LE.NSEFRE) THEN
              INM=NSPINDX(JNM)
              ZPA3(JLEV,ITL,IVAR)=ZFPDAT(INM)
            ELSE
              ZPA3(JLEV,ITL,IVAR)=0.
            ENDIF
          ENDDO
          DO JN=0,NTLMAX
            ZPA3(JLEV,ISPZERO(JN),IVAR)=0.0
          ENDDO  
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COPY AND PACK SPECTRAL DATA.
!              ----------------------------

      IPACK=NPCKFTR
      IEXPB=NEXPBTR
      ISTA=1
      IWRDS=(IX3D-NFPASS)*NTLPEC2G*NFLSUR
      CALL FILLB(IWRDS,ZPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
      IWRDS=NS2D*NTLPEC2G
      CALL FILLB(IWRDS,ZPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

!     ------------------------------------------------------------------

!*       4.    COPY AND PACK SURFACE DATA
!              --------------------------

!*    NOT YET IMPLEMENTED

!     ------------------------------------------------------------------

!*       5.    WRITE TRAJECTORY
!              ----------------

      IREC=1
      ILEN=ISTA-1
      IF(ILEN.GT.IBLEN) THEN
        WRITE(NULOUT,'(A)') ' WRTTL - BUFFER TO SMALL '
        CALL ABOR1('WRTTL: ABOR1 CALLED')
      ENDIF   
      ILEN=((ILEN-1)/512+1)*512
      IB=LOC(ZBUF)
      CALL MIOWRITE(IIOTRAJ,IREC,ILEN,IB,'WAIT')
      CALL MIOCLOSE(IIOTRAJ,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRTTL
