      SUBROUTINE EWRLSGRAD
      
      USE YOMLUN   ,ONLY : NULOUT   ,NULUSR3
      USE YOMDIM   ,ONLY : NDGLG    ,NDGLL    ,NDGSAL   ,NDGENL   ,
     &            NDLON   ,NFLEVG   ,NFTHER   ,
     &            NFPASS  ,LSPT     ,LSPQ     ,LSPL     ,LSPI
      USE YEMDIM   ,ONLY : NG3D3    ,NG2D3
      USE YOMCT0   ,ONLY : CNMEXP   ,NPROC    ,NPRGPNS  ,NPRGPEW  ,
     &            LRUBC   ,LMESSP   ,LOUTPUT  ,LNHDYN   ,NPRINTLEV
      USE YOMCT3   ,ONLY : NSTEP
      USE YOMDYN   ,ONLY : TSTEP
      USE YOMOP    ,ONLY : CNMCA
      USE YOMRIP   ,ONLY : NINDAT   ,NSSSSS
      USE YEMCT0   ,ONLY : LEIOLS   ,LQCPL    ,NECRIPL
      USE YOMMP    ,ONLY : LSPLIT   ,MYPROC   ,MYSETA   ,MYSETB   ,
     &            NFRSTLAT,NLSTLAT
      USE YOMTAG   ,ONLY : MTAGDISTGP
      USE YOMMPI   ,ONLY : MREALT

#ifdef DOC

!**** *EWRLSGRAD* Writes the large scale coupling data from gt3buf
!                into an FA-file

!     Purpose.
!     --------
!     Save the adjoint with respect to the large scale gridpoint coupling
!     into an FA-file (== gradient to LBC)
!     The routine is shaped in such a way that it should work both in
!     shared and distributed memory environment (but DM not yet tested...)

!**   Interface.
!     ----------
!        *CALL* *EWRLSGRAD*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Too many

!     Method.
!     -------
!     The "all in one" technique is favoured: everything is done inside
!     ewrlsgrad:
!     a.- copy the local adjoint coupling data from the buffer to a local
!         array (contains E+I zone only) via esc2r
!     b.- open the gradient FA-file
!     c.- if more than 1 proc are used, those which are not iomaster send
!         their data immediatly
!     d.- the iomaster waits for receiving all the messages (if any),
!         and copies its own data to the final gridpoint array zreelg
!     e.- the fields are written in the file, field by field and level
!         by level (horizontal gridpoint fields)
!
!     For sure, the technical choices are far from optimum as far as 
!     distributed input/ouput are concerned, because only one and sole
!     processor is writing after recollecting every thing from the others.
!     But it should be kept in mind that this routine only is called by
!     configuration 801 and is not devoted to operations.

!     Externals.
!     ----------
!       MPE_SEND,MPE_RECV,MPE_PROBE,FAITOU,FANDAR,FAISAN,FAIRME
!       SC2CGAP,ESC2R

!     Reference.
!     ----------
!       None

!     Author.
!     -------
!       Claude Fischer    * CNRM/GMAP *

!     Modifications.
!     --------------
!        Original : 99-03-15
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      
      REAL ZGT3(NDLON,NG3D3*NFLEVG+NG2D3)
      REAL,ALLOCATABLE:: ZBUFT3(:)
      REAL,ALLOCATABLE:: ZBUFR(:)
      REAL,ALLOCATABLE:: ZREELG(:,:)
      REAL,ALLOCATABLE:: ZREELV(:)
      INTEGER IDATEF(11)
      CHARACTER CLFNAM*16,CLF1*3,CLF2*4,CLF3*5,CLINC*4
      CHARACTER CLLEV*4
      CHARACTER*12 CLFIELD(NG3D3+NG2D3)
!-------------------------------------------------------------------
!*   1. START UP
!    1.1 Initialize and test message passing options

      WRITE(NULOUT,*) ' *** EWRLSGRAD *** '

      IOMASTER=1
      INUML=0
      IF (LMESSP.AND.(NPRGPEW.GT.1)) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: ERROR THIS ROUTINE DOES NOT ',
     &    'ALLOW NPRGPEW STRICTLY BIGGER THAN 1'
        CALL ABOR1('EWRLSGRAD: ABORT CALLED')
      ENDIF
      IF (LMESSP.AND.LSPLIT) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: ERROR THIS ROUTINE DOES NOT ',
     &    'ALLOW LSPLIT TO BE TRUE (FIXED NDLON IS REQUIRED)'
        CALL ABOR1('EWRLSGRAD: ABORT CALLED')
      ENDIF

!    1.2 Initialize and test grid point options

      IF (LRUBC.OR.LQCPL) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: LRUBC AND LQCPL ARE FORBIDDEN'
        CALL ABOR1('EWRLSGRAD: ABORT CALLED')
      ENDIF
      IF (NECRIPL.NE.1) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: NECRIPL MUST BE EQUAL TO 1'
        CALL ABOR1('EWRLSGRAD: ABORT CALLED')
      ENDIF
      IF (LSPL.OR.LSPI) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: NO LIQUID OR ICE WATER WILL BE ',
     &    'WRITTEN IN COUPLING GRADIENT FILE'
      ENDIF
      IF (NFPASS.GT.0) THEN
        WRITE(NULOUT,*) ' EWRLSGRAD: NO PASSIVE TRACER  WILL BE ',
     &    'WRITTEN IN COUPLING GRADIENT FILE'
      ENDIF
      
      IFIELDS=NG3D3*NFLEVG+NG2D3
      IOFFSET=0
      IDIM3D=0
      IDIM2D=0
      
      ZGT3(:,:)=0.

      CLFIELD(:)='LSCGRAD_UNKN'

      IOFFSET=IOFFSET+1
      CLFIELD(IOFFSET)='LSCGRAD_UUUU'
      IOFFSET=IOFFSET+1
      CLFIELD(IOFFSET)='LSCGRAD_VVVV'
      IF (LSPT) THEN
        IOFFSET=IOFFSET+1
        CLFIELD(IOFFSET)='LSCGRAD_TEMP'
      ENDIF
      IF (LSPQ) THEN
        IOFFSET=IOFFSET+1
        CLFIELD(IOFFSET)='LSCGRAD_HUMQ'
      ENDIF
      IF (LNHDYN) THEN
        IOFFSET=IOFFSET+1
        CLFIELD(IOFFSET)='LSCGRAD_PDEP'
        IOFFSET=IOFFSET+1
        CLFIELD(IOFFSET)='LSCGRAD_VDIV'
      ENDIF
      IDIM3D=IOFFSET
      IOFFSET=IOFFSET+1
      CLFIELD(IOFFSET)='LSCGRAD_SURP'
      IDIM2D=IOFFSET-IDIM3D

!cf  itrue_fields is transcendental to all procs (same everywhere)
!    to be specific:
!      - ifields is the total number of fields in gt3buf (including derivatives)
!      - itrue_fields is the true number of fields which are coupled for
!        necripl=1 (basically, u,v,T,q,phat,dhat,surf pressure)
!    thus, the computation of itrue_fields follows closely the tests
!    done in elscot1 for the relaxation

      ITRUE_FIELDS=IDIM3D*NFLEVG+IDIM2D
      IOFFSET=0
      
      IF (NPRINTLEV.GE.1) THEN
        WRITE(NULOUT,*) ' Total number of fields in GT3BUF : ',
     &    IFIELDS,' Number of coupled fields : ',ITRUE_FIELDS
        WRITE(NULOUT,*) ' Split into 3D fields (total)     : ',
     &    NG3D3  ,' (really coupled)         : ',IDIM3D
        WRITE(NULOUT,*) ' Split into 2D fields (total)     : ',
     &    NG2D3  ,' (really coupled)         : ',IDIM2D
      ENDIF
      

!*   2. COPY THE PROCESSOR LOCAL LBC-COUPLING BUFFER
!    2.1 Compute addresses in gt3buf

      LLDER=.TRUE.
      CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,
     & IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,
     & IQT3L,IO3T3L,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,
     & IQT3M,IO3T3M,ILT3M,IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,
     & ISVT3M,ISPT3,ISPT3L,ISPT3M,IEVT3,IAT3,INUL,INUL,INUL,
     & IFIELDS,IFLDSFLT,LLDER,.FALSE.,.FALSE.,1,NFLEVG)
      

!    2.2 Read in gt3buf all the local rows of latitude
!         by the way, the buffer-type of organisation of arpege/aladin
!         is replaced by a horizontal staggering

      IDIM_BUFT3=ITRUE_FIELDS*NDGLL*NDLON
      ALLOCATE(ZBUFT3(IDIM_BUFT3))
      ZBUFT3(:)=0.
      ITIMLEV=1
      DO JGL=NDGSAL,NDGENL
        IOFFSET=(JGL-NDGSAL)*NDLON
        CALL ESC2R(ITIMLEV,LEIOLS,JGL,IFIELDS,ZGT3,NDLON)
        DO JLEV=1,NFLEVG
          IPTR=IUT3+JLEV-1
          DO JLON=1,NDLON
            ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
          ENDDO
        ENDDO
        IOFFSET=IOFFSET+NDGLL*NFLEVG
        DO JLEV=1,NFLEVG
          IPTR=IVT3+JLEV-1
          DO JLON=1,NDLON
            ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
          ENDDO
        ENDDO
        IOFFSET=IOFFSET+NDGLL*NFLEVG
        IF (LSPT) THEN
          DO JLEV=1,NFLEVG
            IPTR=ITT3+JLEV-1
            DO JLON=1,NDLON
              ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
            ENDDO
          ENDDO
          IOFFSET=IOFFSET+NDGLL*NFLEVG
        ENDIF
        IF (LSPQ) THEN
          DO JLEV=1,NFLEVG
            IPTR=IQT3+JLEV-1
            DO JLON=1,NDLON
              ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
            ENDDO
          ENDDO
          IOFFSET=IOFFSET+NDGLL*NFLEVG
        ENDIF
        IF (LNHDYN) THEN
          DO JLEV=1,NFLEVG
            IPTR=ISPD3+JLEV-1
            DO JLON=1,NDLON
              ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
            ENDDO
          ENDDO
          IOFFSET=IOFFSET+NDGLL*NFLEVG
          DO JLEV=1,NFLEVG
            IPTR=ISVD3+JLEV-1
            DO JLON=1,NDLON
              ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
            ENDDO
          ENDDO
          IOFFSET=IOFFSET+NDGLL*NFLEVG
        ENDIF
        IPTR=ISPT3
        DO JLON=1,NDLON
          ZBUFT3(JLON+IOFFSET)=ZGT3(JLON,IPTR)
        ENDDO
      ENDDO
      IOFFSET=0

!*   3. COMMUNICATE THE COUPLING DATA BETWEEN PROCS AND WRITE TO FILE
!    3.1 Open gradient file

      IF (MYPROC.EQ.IOMASTER) THEN
! Open the LS gradient file
        INIMES=1
        INBARP=IFIELDS
        INBARI=0
        CLF1='LSG'
        CLF2=CNMEXP(1:4)
        CLF3='GT3B+'
        KINC=NINT(REAL(NSTEP)*TSTEP/3600.)
        WRITE(CLINC,'(I4.4)') KINC
        WRITE(CLFNAM,'(A3,A4,A5,A4)') CLF1,CLF2,CLF3,CLINC
        CALL FAITOU(IREP,NULUSR3,.TRUE.,CLFNAM,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)
! Setup date
        IDATEF(1) = NINDAT/10000
        IDATEF(2) = (NINDAT-10000*IDATEF(1))/100
        IDATEF(3) = NINDAT-10000*IDATEF(1)-100*IDATEF(2)
        IDATEF(4) = NSSSSS/3600
        IDATEF(5) = 0
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 1
        IDATEF(10)= 0
        IDATEF(11)= 0
        CALL FANDAR(IREP,NULUSR3,IDATEF)
      ENDIF

!    3.2 Send data if more than 1 proc

      INUML=INUML+1
      ITAG=MTAGDISTGP+INUML*IOMASTER*NPROC+MYPROC
      IF ((NPROC.GT.1).AND.(MYPROC.NE.IOMASTER)) THEN
      
        CALL MPE_SEND(ZBUFT3,IDIM_BUFT3,MREALT,
     &      IOMASTER,ITAG,0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1('EWRLSGRAD:ERROR IN MPE_SEND')
      
      ENDIF
      
!    3.3 Receive data and copy to the gridpoint array of iomaster

      IF (MYPROC.EQ.IOMASTER) THEN
! begin of test and work only if iomaster
      
        ALLOCATE(ZREELG(NDGLG*NDLON,ITRUE_FIELDS))
        ALLOCATE(ZREELV(NDGLG*NDLON))
        ZREELG(:,:)=0.
        ZREELV(:)=0.
      
        IF (NPROC.GT.1) THEN

          IDIM_BUFR=NDGLG*NDLON*ITRUE_FIELDS
          ALLOCATE(ZBUFR(IDIM_BUFR))
          ZBUFR(:)=0.
        
          DO JPROC=1,NPRGPNS
            WRITE(NULOUT,*)'JPROC= ',JPROC
            IF (JPROC.NE.IOMASTER) THEN
              ITAG=MTAGDISTGP+INUML*IOMASTER*NPROC+JPROC
              LLWAIT=.FALSE.
              CALL MPE_PROBE(JPROC,ITAG,0,LLWAIT,LLEXIST,IERR)
              WRITE(NULOUT,*)'LLEXIST= ',LLEXIST
            
              IF (LLEXIST) THEN
                ILENMES=IDIM_BUFR
                CALL MPE_RECV(ZBUFR,ILENMES,MREALT,JPROC,ITAG,
     &            0,0,0,ILENR,ISENDER,ITAGR,IERR)
                IF (IERR.LT.0) 
     &            CALL ABOR1('EWRLSGRAD:ERROR IN MPE_RECV')
                IDGLL=ILENR/(NDLON*ITRUE_FIELDS)
              ENDIF
            
              IFSTLAT=NFRSTLAT(JPROC)
              ILSTLAT=NLSTLAT(JPROC)
              IFSTLATOFF=(IFSTLAT-1)*NDLON
            
              DO JFLD=1,ITRUE_FIELDS
                DO JGL=1,IDGLL
                  DO JLON=1,NDLON
                    IGP=JLON+(JGL-1)*NDLON+IFSTLATOFF
                    IGGP=JLON+(JGL-1)*NDLON+(JFLD-1)*NDLON*IDGLL
                    ZREELG(IGP,JFLD)=ZBUFR(IGGP)
                  ENDDO
                ENDDO
              ENDDO
                
            ENDIF
          ENDDO
        
          DEALLOCATE(ZBUFR)
      
        ENDIF
          
        DO JFLD=1,ITRUE_FIELDS
          DO JGL=1,NDGLL
            DO JLON=1,NDLON
              IGP=JLON+(JGL-1)*NDLON
              IGGP=JLON+(JGL-1)*NDLON+(JFLD-1)*NDLON*NDGLL
              ZREELG(IGP,JFLD)=ZBUFT3(IGGP)
            ENDDO
          ENDDO
        ENDDO

!    3.4 Write the LS data into FA-file

        IGPTOTH=NDGLG*NDLON
        IFIELDOFF=0
        LLSPEC=.FALSE.

        DO JFLD=1,IDIM3D
          DO JLEV=1,NFLEVG
            WRITE(CLLEV,'(A1,I3.3)') 'S',JLEV
            IFLD=JLEV+(JFLD-1)*NFLEVG
            ZREELV(1:IGPTOTH)=ZREELG(1:IGPTOTH,IFLD)
            CALL FAIENC(IREP,NULUSR3,CLLEV,JLEV,CLFIELD(JFLD),
     &        ZREELV,LLSPEC)
            IF (LOUTPUT)
     &        WRITE(NULOUT,'(2X,A,I3.3,'' WRITTEN TO ALADIN FILE '')')
     &        CLFIELD(JFLD),JLEV
          ENDDO
        ENDDO
        IFIELDOFF=IFIELDOFF+NFLEVG*IDIM3D
        DO JFLD=1,IDIM2D
          CLLEV='SURF'
          ZREELV(1:IGPTOTH)=ZREELG(1:IGPTOTH,JFLD+IFIELDOFF)
          CALL FAIENC(IREP,NULUSR3,CLLEV,1,CLFIELD(JFLD+IDIM3D),
     &      ZREELV,LLSPEC)
          IF (LOUTPUT)
     &      WRITE(NULOUT,'(2X,A,'' WRITTEN TO ALADIN FILE '')')
     &      CLFIELD(JFLD+IDIM3D)
        ENDDO

!    3.5 Close the gradient file

        CALL FAIRME(IREP,NULUSR3,'UNKNOWN')
      
        DEALLOCATE(ZREELG)
        DEALLOCATE(ZREELV)
        
! end of test on iomaster
      ENDIF
      
      DEALLOCATE(ZBUFT3)
      
      RETURN
      END SUBROUTINE EWRLSGRAD
