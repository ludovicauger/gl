      SUBROUTINE FPEZO2H(CDCONF)
      USE YOMMUL , ONLY: MLAT, NSTKSZ, NSTKINC, NTSKCA
      USE YOMCT0,  ONLY: NTASKS, LMESSP
      USE YOMIOS,  ONLY: LTRACEIO
      USE PTRFPB2, ONLY: MATS0    ,MAHS0    ,MATSI    ,MAFIS    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,NFPVT0
      USE PTRFP4,  ONLY: NFLDFPP
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &                      NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,
     &                      NPCKFFPP ,NEXPBFPP ,LIOFPD   ,LIOFPP   
      USE YOMDFPB  , ONLY : NLENDFPBL,NSTADFPB 
      USE YOMPFPB  , ONLY : NLENPFPBL,NSTAPFPB
      USE YOMFPEZO , ONLY : NFPROMEL, NFPEL, EZOBUF, EZOBUFAUX,
     &                      GFPAUXBUF,NLENAUXFPBL,NSTAFPAUX,NSTREFP,
     &                      LMLEZO 
      USE YOMFPSC2 , ONLY : NFPTBSRL
      USE YOMDIM   , ONLY : NFPPHYB, NFPDYNB
      USE YOMFP4   , ONLY : NPHYFPB,NCFUFPB, NXFUFPB
      USE YOMFP4L  , ONLY : NDYNFPL
      USE YOMFPIOE , ONLY : CIOFPE   ,NIOFPE   ,NBLIOFPE ,NIOBFFPE ,
     &               NPCKFFPE ,NEXPBFPE, LIOFPEZO, NIOFPED, NIOFPEP,
     &               NBLIOEDFP, NBLIOEPFP,CIOFPEP,CIOFPED
      USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNAM3DS  ,
     &             CNAM2DS, CNFIS, CNLSM, CNRDST, CNSDOG, CNST
      USE YOMRFPDS , ONLY : NRFPOS
      USE YOMFPC   , ONLY : NFPCLI
      USE YOMMP    , ONLY : MYPROC


#ifdef DOC       
! FPEZO2H: Caller for FPEZO2M+post events out of multitask loop

! **      Purpose:
!         --------
!          Prepare for multitasking loop in FPEZO2M
!          FPEZO2M is called  twice, once for looping EPOS
!          and once for looping ENDEPOS 
!          (looping only in shared memory case)
!          Post events of loop: biperiodicization
!**      Interface.
!        ----------
!        *CALL* *FPEZO2H(CDCONF)

!        Explicit arguments :  CDCONF - 'P' or 'D' for phys. or dyn.
!        ------------------

!        Implicit arguments :  see USE above
!        --------------------

!        Externals: FPEZO2M,TSKSTART,TSKWAIT,MIOOPEN,FPEZONE,FPCLIPHY,FPNILPHY
!        ---------
!     Author.
!     -------
!        G. Radnoti  

!     Modifications.
!     --------------
!        Original : 98-09-29
#endif
      IMPLICIT LOGICAL(L)
      EXTERNAL FPEZO2M
      CHARACTER*1 CDCONF
      CHARACTER*120 CLIOFPD,CLIOFPP 
      CHARACTER*16 CLNAME(NFPVT0) 
      REAL, ALLOCATABLE :: ZROW(:,:)
      REAL, ALLOCATABLE :: ZCIBUF1(:)
      LOGICAL, ALLOCATABLE :: LLCLI(:), LLNIL(:), LLBIP(:)
      CHARACTER, ALLOCATABLE :: CLP*16(:)       
!  interface for calling EPOS and ENDEPOS 
       DO JLAG=1,2
        IF (JLAG.EQ.1) THEN
          LLAG=.FALSE.
        ELSE
          LLAG=.TRUE.
        ENDIF
!Allocation of temporary buffer for EPOS
        IF (.NOT.LLAG) THEN
             IF (CDCONF.EQ.'D') THEN
               IFIELDS=NFPDYNB
               ILEN1=NLENDFPBL
               IF (LIOFPD) THEN
                   IF (LMLEZO) THEN
                     IUSERS=NTASKS+1
                   ELSE
                     IUSERS=1
                   ENDIF
                   CLIOFPD='miodynaux'
                   CALL MIOOPEN(CLIOFPD,IIOFPD,'RAW',NFPTBSRL,IUSERS,
     &             LTRACEIO,.TRUE.) 
                   IIO=IIOFPD 
               ENDIF
             ELSE
                IFIELDS=NFPDYNB
                ILEN1=NLENPFPBL
                IF (LIOFPP) THEN
                   IF (LMLEZO) THEN
                     IUSERS=NTASKS+1
                   ELSE
                     IUSERS=1
                   ENDIF
                   CLIOFPP='miophyaux'
                   CALL MIOOPEN(CLIOFPP,IIOFPP,'RAW',
     &             NFPTBSRL,IUSERS,
     &             LTRACEIO,.TRUE.)
                   IIO=IIOFPP                  
                ENDIF              
             ENDIF
             IF (.NOT.ALLOCATED(ZCIBUF1)) 
     &            ALLOCATE(ZCIBUF1(ILEN1))
             INUMSEG=NFPTBSRL
        ELSE 
             INUMSEG=(NFPEL-1)/NFPROMEL + 1
             ILEN1=0
             IF (.NOT.ALLOCATED(ZCIBUF1)) 
     &            ALLOCATE(ZCIBUF1(ILEN1))
             IFIELDS=1             
        ENDIF  
        MLAT=0
        IF (LMLEZO) THEN
         DO JROC=1,NTASKS-1
           NTSKCA(3,JROC)=JROC
           NTSKCA(5,JROC)=NSTKSZ
           NTSKCA(7,JROC)=NSTKINC
#ifdef SX4
           CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),
     &      FPEZO2M,CDCONF,LLAG,
     &      ZCIBUF1,ILEN1,IFIELDS,INUMSEG,IIO)
#else
           CALL TSKSTART(NTSKCA(1,JROC),FPEZO2M,CDCONF,LLAG,
     &      ZCIBUF1,ILEN1,IFIELDS,INUMSEG,IIO)
#endif
         ENDDO
         CALL FPEZO2M(CDCONF,LLAG,ZCIBUF1,ILEN1,
     &    IFIELDS,INUMSEG,IIO)
         DO JROC=1,NTASKS-1
           CALL TSKWAIT(NTSKCA(1,JROC))
         ENDDO
        ELSE
         CALL FPEZO2M(CDCONF,LLAG,ZCIBUF1,ILEN1,
     &     IFIELDS,INUMSEG,IIO)
        ENDIF
! POST EVENTS OF EPOS: allocations, biper (through FPEZONE)       
       IF (.NOT.LLAG) THEN
           INUMSEG=(NFPEL-1)/NFPROMEL + 1
!   Allocate EZOBUF, EZOBUFAUX (after EPOS)   
           IF (.NOT.LIOFPEZO) THEN 
            ILENEZOBUF=INUMSEG*NFPROMEL*IFIELDS
           ELSE
             ILENEZOBUF=1
           ENDIF
           IF (.NOT.ALLOCATED(EZOBUF))
     &       ALLOCATE(EZOBUF(ILENEZOBUF)) 
           ILENEZOAUX=INUMSEG*NFPROMEL*NFPVT0
           IF (CDCONF.EQ.'P'.AND..NOT.ALLOCATED(EZOBUFAUX))
     &        ALLOCATE(EZOBUFAUX(ILENEZOAUX))        
           IF (CDCONF.EQ.'D') THEN
              ALLOCATE(LLBIP (NDYNFPL))
              LLBIP(:)=.TRUE.           
              CALL FPEZONE(ZCIBUF1,ILEN1,NDYNFPL,NFPDYNB,IIO,
     &        NIOBFFPD,NBLIOFPD,LIOFPD,NSTADFPB,NPCKFFPD,
     &        NEXPBFPD,EZOBUF,LIOFPEZO,NIOFPED,
     &        NBLIOEDFP,NPCKFFPE,NEXPBFPE,ILENEZOBUF,LLBIP)
              DEALLOCATE(LLBIP)              
           ELSE
! Settings for dummy call of FPCLIPHY&FPNILCLI
! so that no unnecessary biper to be done afterwards for phys fields           
           
              INUMFP=NPHYFPB+NCFUFPB+NXFUFPB
              IFLDROW=NFPPHYB
              ALLOCATE(CLP(INUMFP))
              DO JFLD=1,INUMFP
                IF (NPHYFPB.GT.0.AND.JFLD.LE.NPHYFPB) THEN
                  CLP(JFLD)=CNAMPDS(NFLDFPP(JFLD))
                ELSEIF (NCFUFPB.GT.0.AND.
     &           JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB) THEN
                  CLP(JFLD)=CNAMCDS(NFLDFPP(JFLD))
                ELSEIF (NXFUFPB.GT.0.AND.JFLD.GT.NPHYFPB+NCFUFPB) THEN
                  CLP(JFLD)=CNAMXDS(NFLDFPP(JFLD))
                ENDIF
              ENDDO
              ALLOCATE(ZROW(1,MAX(IFLDROW,NRFPOS)))
              ZROW(:,:)=0.
              ALLOCATE(LLCLI (MAX(INUMFP,NFPVT0)))
              ALLOCATE(LLNIL (INUMFP))
              ALLOCATE(LLBIP (MAX(INUMFP,NFPVT0)))
              LLCLI (:)=.FALSE.
              LLNIL (:)=.FALSE.
              LLBIP (:)=.TRUE.
! Decide which field to be biper-ed; which not              
              IF (NFPCLI.GT.0) THEN
                CALL FPCLIPHY(INUMFP,1,1,ZROW,IFLDROW,1,LLCLI,
     &           ZROW,NRFPOS,CLP)
              ENDIF
              CALL FPNILPHY(INUMFP,1,1,ZROW,IFLDROW,1,LLNIL,
     &         ZROW,NFPVT0,ZROW,NRFPOS,CLP)
              DO J=1,INUMFP
               LLBIP(J)=.NOT.(LLNIL(J).OR.LLCLI(J)) 
              ENDDO                  
              CALL FPEZONE(ZCIBUF1,ILEN1,INUMFP,NFPPHYB,IIO,
     &        NIOBFFPP,NBLIOFPP,LIOFPP,NSTAPFPB,NPCKFFPP,
     &        NEXPBFPP,EZOBUF,LIOFPEZO,NIOFPEP,
     &        NBLIOEPFP,NPCKFFPE,NEXPBFPE,ILENEZOBUF,LLBIP)
              DEALLOCATE(CLP)
              DEALLOCATE(LLNIL)
              
! Same dummy call of FPCLIPHY for aux fields                   
              CLNAME(:)=' '
              IF (MAFIS.GT.0) THEN
!       Interpolated orography
                CLNAME(MAFIS)=CNFIS
              ENDIF
              IF (MATS0.GT.0) THEN
!       Surface temperature
                CLNAME(MATS0)=CNST
              ENDIF
              IF (MATSI.GT.0) THEN
!       Interpolated surface temperature
                CLNAME(MATSI)=CNRDST
              ENDIF
             IF (MAHS0.GT.0) THEN
!       Relative surface moisture
                 CLNAME(MAHS0)='SURFHUMI.RELATIV'
             ENDIF
             IF (MASDO.GT.0) THEN
!       Standard deviation of orography (times g)
               CLNAME(MASDO)=CNSDOG
             ENDIF
             IF (MADOU.GT.0) THEN
!       First component of vector anisotropy
                CLNAME(MADOU)='SURF.U.ANISO.DIR'
             ENDIF
             IF (MADOV.GT.0) THEN
!       Second component of vector anisotropy
               CLNAME(MADOV)='SURF.V.ANISO.DIR'
             ENDIF
             IF (MAACT.GT.0) THEN
!       Land-sea mask
                 CLNAME(MAACT)=CNLSM
             ENDIF
             LLCLI (:)=.FALSE.
             LLBIP (:)=.TRUE.
             IF (NFPCLI.GT.0) THEN
                CALL FPCLIPHY(NFPVT0,1,1,ZROW,NFPVT0,1,LLCLI,ZROW,
     &          NRFPOS,CLNAME)
             ENDIF
             DO J=1,NFPVT0
              LLBIP(J)=.NOT.LLCLI(J)
             ENDDO 
      
              CALL FPEZONE(GFPAUXBUF,NLENAUXFPBL,NFPVT0,NFPVT0,IDUM,
     &        IDUM,IDUM,.FALSE.,NSTAFPAUX,NPCKFFPP,
     &        NEXPBFPP,EZOBUFAUX,.FALSE.,IDUM,IDUM,NPCKFFPE,
     &        NEXPBFPE,ILENEZOAUX,LLBIP)
              DEALLOCATE(ZROW)
              DEALLOCATE(LLBIP)
              DEALLOCATE(LLCLI)               
           ENDIF
       ELSE
!   Deallocate EZOBUFAUX (after ENDEPOS), EZOBUF
!          is still needed for WRHFP
              IF (ALLOCATED(EZOBUFAUX)) DEALLOCATE(EZOBUFAUX)                   
       ENDIF   
       ENDDO
!   Deallocate ZCIBUF1 
       IF (ALLOCATED(ZCIBUF1)) DEALLOCATE(ZCIBUF1)
       RETURN
       END 

