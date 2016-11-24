      PROGRAM BUFR_SCREEN_SMOS

      CALL DO_BUFR_SCREEN_SMOS

      CONTAINS

      SUBROUTINE DO_BUFR_SCREEN_SMOS
!
!**** *BUFR_SCREEN_SMOS*
!
!
!     PURPOSE.
!     --------
!         FILTER SMOS BUFR MESSAGES FROM INPUT FILE
!         ACCORDING TO REQUESTED INCIDENT ANGLES AND
!         POLARISATION.
!
!
!**   INTERFACE.
!     ----------
!
!          NONE.
!
!     METHOD.
!     -------
!
!          NONE.
!
!     EXTERNALS.
!     ----------
!
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     REFERENCE.
!     ----------
!
!          NONE.
!
!     AUTHOR.
!     -------
!
!          M. DRAGOSAVAC    *ECMWF*    1/05/2010
!
!
!     MODIFICATIONS.
!     --------------
!
!         J. MUNOZ SABATER  *ECMWF*    Mars 2011   Thinning approach improved and subset lenght optimized 
!         J. MUNOZ SABATER  *ECMWF*    Aprl 2012   Add option to select only smos gps collocated to ECMWF reduced GG
!         P. Marguinaud *Meteo-France* Mar. 2013   Move MPI code in a subroutine
!
!
      IMPLICIT LOGICAL(O,G), CHARACTER*8(C,H,Y)
!
      include "mpif.h"
!
!-- BUFR variable

      integer, parameter :: JPRD = selected_real_kind(13,300)

      integer, parameter :: jsup =   9
      integer, parameter :: jsec0=   3
      integer, parameter :: jsec1=  40
      integer, parameter :: jsec2=  4096
      integer, parameter :: jsec3=   4
      integer, parameter :: jsec4=   2
      integer, parameter :: jelem=320000
      integer, parameter :: jbufl=512000
      integer, parameter :: jbpw =  32
      integer, parameter :: jwork=40960000
      integer, parameter :: jkey=46
!      integer, parameter :: jbyte=500000
      integer, parameter :: kelem=10000
      integer, parameter :: kvals=4096000

      integer, dimension(jbufl) :: kbuff, kbufr
      integer, dimension(jsup)  :: ksup
      integer, dimension(jsec0) :: ksec0
      integer, dimension(jsec1) :: ksec1
      integer, dimension(jsec2) :: ksec2
      integer, dimension(jsec3) :: ksec3
      integer, dimension(jsec4) :: ksec4
      integer, dimension(jsec3) :: ksec31
      integer, dimension(jkey)  :: key
      real*8,    dimension(kvals) :: values, vals
      integer                   :: valw,valf
      integer                   :: valgp
      real*8                    :: val,val1
      integer, dimension(kelem) :: ktdlst
      integer, dimension(kelem) :: ktdexp
      integer, dimension(kelem) :: kdata
      integer                   :: kbox

      integer                   :: kbufl
      integer                   :: ktdlen
      integer                   :: ktdexl
      integer                   :: kapp
      integer                   :: klen
      integer, dimension(kvals) :: kboxr


      character(len= 64), dimension(kelem) :: cnames, cname
      character(len= 24), dimension(kelem) :: cunits, cunit
      character(len= 80), dimension(kvals) :: cvals
      character(len= 24), dimension(kelem) :: cboxu
      character(len= 64), dimension(kelem) :: cboxn
!

      REAL*8  VALUES1(KVALS),VALUES2(KVALS)
!
      CHARACTER*256 CARG(8)
!
      CHARACTER*255 CRQFILE,CINFILE,COUTFILE,CREMFILE
      CHARACTER*3   CCC

      INTEGER :: RANK,SIZE,MY_PROC,NPES,PROC_TO_RECEIVE
      INTEGER :: PROC_TO_RECEIVE_LAST
      INTEGER :: STAT(MPI_STATUS_SIZE)
      INTEGER :: MY_PROC0 , TAG
      INTEGER :: ST_SOURCE,ST_TAG,ST_COUNT,TAG1,TAG2,TAG3
      INTEGER :: TAG4,TAG5,TAG6
      INTEGER :: IUNIT2(32),IUN(32)
      INTEGER, ALLOCATABLE    :: I__smos_grdpt_id(:)
      INTEGER                 :: Igpt, iv_count, i_totalnbrgpt, iv_i
      INTEGER, DIMENSION(160) :: INCIDENCE_ANGLE
      INTEGER                 :: NO_ANGLES
      INTEGER                 :: WATER_FRACTION
      INTEGER                 :: SMOS_IF         ! smos info flag 025174 flag table entry
      INTEGER, DIMENSION(  4) :: POLARISATION
      REAL*8                  :: delta
      LOGICAL                 :: lsmosids
      LOGICAL                 :: found

      NAMELIST/CONFIG_OBS_SMOS/ NO_ANGLES,DELTA,POLARISATION,INCIDENCE_ANGLE,WATER_FRACTION,SMOS_IF,LSMOSIDS
!
!     EXTERNAL GETARG
!                                                                       
!
!     ------------------------------------------------------------------
!*          1. GET FILE NAMES.
!              ---------------
 100  CONTINUE
!
      CALL MPI_INIT(IERR)
      CALL MPI_COMM_RANK(MPI_COMM_WORLD, RANK,IERR)
      CALL MPI_COMM_SIZE(MPI_COMM_WORLD, SIZE,IERR)

      IREAD=0
      ISING=0
      IMULTI=0
      IFILTER=0
      ITOTAL_T=0
      IREM=0
      INCIDENCE_ANGLE=-999
      POLARISATION=-999
!
      NBYTES=JBPW/8
      JBYTE=JBUFL*NBYTES
!
      CRQFILE=' '
      CINFILE=' '
      COUTFILE=' '
      CREMFILE=' '
      OCREMFILE=.FALSE.
!
!              GET ARGUMENTS
!
!              1)  REQUEST FILE NAME
!              2)  INPUT FILE NAME
!              3)  OUTPUT FILE NAME
!
      NARG=IARGC()
      IF(NARG.lt.6) THEN
         PRINT*,'USAGE -- smos_bufr_filter -r request -i infile -o outfile'
         PRINT*,'                     -t remfile'
         STOP
      END IF
      DO 101 J=1,NARG
      CARG(J)=' '
      CALL GETARG(J,CARG(J))
 101  CONTINUE
!
      DO 102 J=1,NARG,2
      IF(CARG(J).EQ.'-i') THEN
         CINFILE=CARG(J+1)
      ELSEIF(CARG(J).EQ.'-o') THEN
         COUTFILE=CARG(J+1)
      ELSEIF(CARG(J).EQ.'-r') THEN
         CRQFILE=CARG(J+1) 
      ELSEIF(CARG(J).EQ.'-t') THEN
         CREMFILE=CARG(J+1)
         ocremfile=.true.
      ELSE
          CYCLE
          !PRINT*,'USAGE -- smos_bufr_filter -r request -i infile -o outfile'
          !PRINT*,'                     -t remfile'
          !STOP
      END IF
 102  CONTINUE
!
!
!
!*          1.1 OPEN IN REQUEST
!               ---------------
 110  CONTINUE
!
      OPEN(47,FILE=trim(CRQFILE),IOSTAT=IOS,STATUS='OLD')
      IF(IOS /= 0) THEN
         PRINT*,'OPEN ERROR ',IOS,' ON FILE ',CRQFILE
         CALL EXIT(2)
      END IF
!
!*          1.2 READ IN REQUEST
!               ---------------
 120  CONTINUE
!
!               Incidence angles in namelist
!
      READ (47,NML=CONFIG_OBS_SMOS)
      WRITE(*,NML=CONFIG_OBS_SMOS)

!
!*          1.2b READ SELECTED GRID POINTS FOR THIS RESOLUTION
!               ----------------------------------------------
     
     IF (lsmosids) THEN

       open(unit=88,file='smosids',status='old')
       iv_count=0
       do
!      read size of file
         read(88,*,iostat=ios,end=500) i_totalnbrgpt 
          if (ios /= 0) THEN
            WRITE(0,*)'file with smos ids corrupted. Please, revise'           
            call bexit(2)
          endif
          iv_count=iv_count+1
       end do
 500   continue
       rewind(88)
       print*, 'number of registers:',iv_count

       allocate(I__smos_grdpt_id(iv_count))
       I__smos_grdpt_id(:)=0

!      Read grid ids
       do iv_i = 1,iv_count
         read(88,*) I__smos_grdpt_id(iv_i)
!         print*, iv_i, ' id is:',I__smos_grdpt_id(iv_i)
       end do

       close(88)

     END IF

!
!---------------------------------------------------------------------
!*          1.3 OPEN FILE CONTAINING BUFR DATA.
!               -------------------------------
 130  CONTINUE
!
      IRET=0 
!
      IF(RANK == 0) THEN
       CALL PBOPEN(IUNIT,trim(CINFILE),'R',IRET)
       IF(IRET.EQ.-1) STOP 'OPEN FAILED'
       IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
       IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
!
       CALL PBOPEN(IUN(1),trim(COUTFILE),'W',IRET)
      END IF
!
      IF(CREMFILE.NE.' ') then
         CCC(1:1)='.'
         DO I=1,SIZE-1
         WRITE(CCC(2:3),'(I2.2)') I
         CALL PBOPEN(IUNIT2(i),trim(CREMFILE)//CCC,'W',IRET)
         IF(IRET.EQ.-1) STOP 'OPEN FAILED'
         IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
         IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
         END DO
      END IF
!
      MY_PROC=0
      MY_PROC0=0
      TAG=0
      TAG1=1
      TAG2=2
      TAG3=3
      TAG4=4
      TAG5=5
      PROC_TO_RECEIVE=0

!     ----------------------------------------------------------------- 
!*          2.  READ BUFR MESSAGE.
!               ------------------
 200  CONTINUE
!
      IF(RANK == 0) THEN
         IERR=0
         KBUFL=0
         IRET=0

         CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
         IF(IRET.EQ.-1) THEN
            IF(SIZE > 1) THEN
               PROC_TO_RECEIVE_LAST=PROC_TO_RECEIVE
               MY_PROC0=0

               IF(PROC_TO_RECEIVE_LAST /= SIZE-1) THEN
                 DO I=1,PROC_TO_RECEIVE_LAST
                  MY_PROC0=MY_PROC0+1
                  CALL MPI_RECV(KBUFL1,1,MPI_INTEGER,MY_PROC0,TAG5,&
                           & MPI_COMM_WORLD,STAT,IERR)
!                 print*,'Received KBUFL1 ',' process ',rank
                  CALL MPI_RECV(KBUFR,KBUFL1,MPI_INTEGER,MY_PROC0,TAG6,&
                           & MPI_COMM_WORLD,STAT,IERR)
!                 print*,'Received KBUFR ','  process ',rank


                  IF(KBUFL1 /= 1) THEN
                   ILNGTH=KBUFL1*NBYTES
                   CALL PBWRITE(IUN(1),KBUFR,ILNGTH,IRET)
                   IF(IRET.EQ.-1) THEN
                    PRINT*,'WRITE ERROR ON FILE ',COUTFILE(1:K)
                    CALL EXIT(2)
                   END IF
                   IMULTI=IMULTI+1
                  END IF
                 END DO
               END IF

               IRET=-1
               PROC_TO_RECEIVE=0
               DO I=1,SIZE-1
               PROC_TO_RECEIVE=PROC_TO_RECEIVE+1
               CALL MPI_SEND(IRET,1,MPI_INTEGER, PROC_TO_RECEIVE,TAG1,&  
                        & MPI_COMM_WORLD, IERR)
               END DO

               MY_PROC0=0
               ITOTAL_T=0
               IFILTER_T=0

               DO I=1,SIZE-1
               MY_PROC0=MY_PROC0+1
               CALL MPI_RECV(ITOTAL,1,MPI_INTEGER,MY_PROC0,TAG ,&  
                        & MPI_COMM_WORLD,STAT,IERR)
               ITOTAL_T=ITOTAL_T+ITOTAL
               CALL MPI_RECV(IFILTER,1,MPI_INTEGER,MY_PROC0,TAG4,&  
                       &  MPI_COMM_WORLD,STAT,IERR)
               IFILTER_T=IFILTER_T+IFILTER
               END DO

            END IF

            PRINT*,'NUMBER OF MESSAGES READ          ',IREAD
            PRINT*,'NUMBER OF OBSERVATIONS READ      ',ITOTAL_T
            PRINT*,'NUMBER OF MESSAGES FILTERED      ',IMULTI
            IF(SIZE > 1) then
             PRINT*,'NUMBER OF FILTERED OBSERVATIONS  ',IFILTER_T
            ELSE
             PRINT*,'NUMBER OF FILTERED OBSERVATIONS  ',IFILTER
            END IF
            GO TO 400
         END IF

         IF(IRET.EQ.-2) STOP 'FILE HANDLING PROBLEM' 
         IF(IRET.EQ.-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
!
         IREAD=IREAD+1
         JLEN=KBUFL
         KBUFL=KBUFL/NBYTES+1

         IF(size > 1) THEN
           proc_to_receive=proc_to_receive+1
           if(proc_to_receive >= size ) proc_to_receive=1

           call MPI_SEND(IRET,1,MPI_INTEGER, proc_to_receive,tag1,&  
                        & MPI_COMM_WORLD, ierr)
!          print*,'sent IRET to process ',proc_to_receive

!
!          Send bufr message to my_proc slave processors
!          ---------------------------------------------
!
           CALL MPI_SEND(KBUFL,1,MPI_INTEGER, PROC_TO_RECEIVE,TAG2,&  
                         & MPI_COMM_WORLD, IERR)
!          print*,'sent KBUFL to process ',proc_to_receive
           call MPI_SEND(KBUFF(1),KBUFL,MPI_INTEGER,&    
                        & PROC_TO_RECEIVE,TAG3,&           
                        & MPI_COMM_WORLD, ierr)
!          print*,'sent KBUFF to process ',proc_to_receive
!-------------------------------------------------------------------------
           IF(PROC_TO_RECEIVE == SIZE-1) THEN
             MY_PROC0=0

             DO I=1,SIZE-1
              MY_PROC0=MY_PROC0+1
              call MPI_RECV(KBUFL1,1,MPI_INTEGER,MY_PROC0,TAG5,&   
                       & MPI_COMM_WORLD,STAT,IERR)
!             print*,'Received KBUFL1 ',' process ',rank
              call MPI_RECV(KBUFR,KBUFL1,MPI_INTEGER,MY_PROC0,TAG6,&  
                      &  MPI_COMM_WORLD,STAT,IERR)
!             print*,'Received KBUFR ','  process ',rank


              IF(KBUFL1 /= 1) THEN
               ILNGTH=KBUFL1*NBYTES
               CALL PBWRITE(IUN(1),KBUFR,ILNGTH,IRET)
               IF(IRET.EQ.-1) THEN
                PRINT*,'WRITE ERROR ON FILE ',COUTFILE(1:K)
                CALL EXIT(2)
               END IF
               IMULTI=IMULTI+1
              END IF
             END DO

           END IF
         END IF
!     ----------------------------end of rank 0----

      ELSEIF(RANK /= 0 .OR. SIZE == 1) THEN
         IF(SIZE > 1) THEN

!
           MY_PROC0=0

           CALL MPI_RECV(IRET,1,MPI_INTEGER,MY_PROC0,TAG1,&  
                        & MPI_COMM_WORLD,STAT,IERR)
!          print*,'Received IRET ',' process', rank,IRET
           IF(IRET == -1 )THEN
!             PRINT*,'NUMBER OF SUBSETS     ',ITOTAL,'PROC=',rank
!             PRINT*,'NUMBER OF MESSAGES    ',IREAD ,'PROC=',rank
              PROC_TO_RECEIVE=0
              call MPI_SEND(ITOTAL,1,MPI_INTEGER, PROC_TO_RECEIVE,TAG,&  
                        & MPI_COMM_WORLD, IERR)
              call MPI_SEND(IFILTER,1,MPI_INTEGER, PROC_TO_RECEIVE,TAG4,&  
                       & MPI_COMM_WORLD, IERR)
              GO TO 400
           END IF

           CALL MPI_RECV(KBUFL,1,MPI_INTEGER,MY_PROC0,TAG2,&  
                        & MPI_COMM_WORLD,STAT,IERR)
!          print*,'Received KBUFL ',' process ',rank
           CALL MPI_RECV(KBUFF,KBUFL,MPI_INTEGER,MY_PROC0,TAG3,&  
                        & MPI_COMM_WORLD,STAT,IERR)
!          print*,'Received KBUFF ','  process ',rank

         END IF
!
!     -----------------------------------------------------------------
!*          2.1 EXPAND BUFR MESSAGE SECTION 0,1,2
!               ---------------------------------
 210     CONTINUE
!
         IERR=0
         CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,IERR)
         IF(IERR.NE.0) GO TO 200
!
         ITOTAL=ITOTAL+KSUP(6)
         IREAD=IREAD+1
!
!            2.1.1  UNPACK KEY
!
         CALL BUUKEY(KSEC1,KSEC2,KEY,KSUP,KERR)
!
!
!*           2.2 CHECK IF MESSAGE CONTAIN SUBSETS
!                --------------------------------
 220     CONTINUE
!
!            2.3 MULTI-SUBSET MESSAGE
!
 230     CONTINUE
!
         IF(KSUP(6).GT.1)  THEN
            KEL=KVALS/KSUP(6)
            IF(KEL.GT.JELEM) KEL=JELEM
         ELSE
            KEL=KELEM
         END IF
!
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&  
                    & KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
!
         IF(IERR.NE.0) CALL EXIT(2) 
!
!*          2.4 PRINT EXPANDED BUFR MESSAGE.
!               ----------------------------
 240     CONTINUE
!
         CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
         IF(KERR.NE.0) CALL EXIT(2)
!
!            2.5 COLLECT REQUESTED MESSAGES.
!
 250     CONTINUE
!
         IERR=0
!
         ISUBSET=0
         OREQ=.FALSE.
         DO I=1,KSEC3(3)
          IJ=(I-1)*KEl
          VAL=VALUES(24+IJ)
          valgp=VALUES(4+IJ)
          val1=VALUES(22+IJ)
          valw=VALUES(23+IJ)
          valf=values(31+IJ)

!   Check if grid point identifier is in the list

         found=.false.

         IF (lsmosids) THEN
           do ix=1,iv_count
              if(valgp == I__smos_grdpt_id(ix)) then
                found=.true.
!                print*,'gridpoint_id=',valgp
                exit
              end if
           end do
         ELSE
           found=.true.
         END IF

         IF (found) THEN
          DO J=1,NO_ANGLES
           IF(valw >= 0 .and. valw <= WATER_FRACTION ) THEN 
             IF(ibits(valf,0,1) .eq. 0) THEN ! Only if no RFI according to SMOS INFO flag
!            IF(iand(valf,1024) .eq. SMOS_IF ) THEN  !Milan code not correct in this line
              IF(ibits(valf,4,1) .eq. SMOS_IF ) THEN  !correct code to get AF-FOV       
               IF(VAL > DFLOAT(INCIDENCE_ANGLE(J))-delta .AND. &   
                 & VAL < DFLOAT(INCIDENCE_ANGLE(J))+delta ) THEN
                DO iw=1,4
                 if(nint(val1) == polarisation(iw)) then
                    OREQ=.true.
!                   Save requested subsets
                    ISUBSET=ISUBSET+1
                    IX=(ISUBSET-1)*KEL
                    DO IZ=1,KTDEXL
                      VALUES1(IZ+IX)=VALUES(IZ+IJ)
                    END DO
                 END IF
                END DO  ! iw
               END IF   ! val
              END IF    ! valf
             END IF     ! valf
            END IF      ! valw
           END DO       ! J
          END IF        ! found
         END DO         ! I
         
         KSEC31(1)=KSEC3(1)
         KSEC31(2)=KSEC3(2)
         KSEC31(3)=ISUBSET
         KSEC31(4)=KSEC3(4)
            
         IF(KSEC31(3) == 0.AND.OCREMFILE) THEN
              CALL PBWRITE(IUNIT2(RANK),KBUFF,JLEN,IRET)
              IF(IRET.EQ.-1) THEN
                 WRITE(*,'(A,A)') 'WRITE ERROR ON ',trim(CREMFILE)
                 CALL EXIT(2)
              END IF
              IREM=IREM+1
              GO TO 200
         END IF
!     -----------------------------------------------------------------
!*          3. PACK BUFR MESSAGE BACK INTO BUFR.
!              ---------------------------------
 300     CONTINUE
!
         KBUFL=JBUFL
!
!        GET REPLICATION FACTORS
!
         IF(KSEC31(3) /= 0) then
            KK=0
            DO 301 K=1,KSUP(5)
            IF(KTDEXP(K)==31001.OR.KTDEXP(K)==31002.OR. & 
              & KTDEXP(K)==31011.OR.KTDEXP(K)==31012) THEN
               KK=KK+1
               KDATA(KK)=NINT(VALUES1(K))
            END IF
 301        CONTINUE
!
            KDLEN=2
            IF(KK /= 0) KDLEN=KK
!
!*          3.2 ENCODE DATA INTO BUFR MESSAGE.
!               ------------------------------
 320        CONTINUE
!
!           Create key if multi subset data
!
            KEY(15)=NINT(VALUES1(1))
            KEY(14)=KSEC31(3)
            CALL BUPKEY(KEY,KSEC1,KSEC2,IERR)
            IERR=0
            CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC31,KSEC4,&  
                     & KTDLEN,KTDLST,KDLEN,KDATA,KEL,&      
                     & KVALS,VALUES1,CVALS,KBUFL,KBUFR,IERR)
!
            IF(IERR /= 0) then
               CALL EXIT(2)
            END IF
!
            ILNGTH=KBUFL*NBYTES
!
            IF(OREQ) THEN
             IF( SIZE > 1) THEN
               PROC_TO_RECEIVE=0
               KBUFL1=KBUFL
               CALL MPI_SEND(KBUFL1,1,MPI_INTEGER, PROC_TO_RECEIVE,TAG5,&  
                        & MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFL to process ',proc_to_receive
              CALL MPI_SEND(KBUFR,KBUFL1,MPI_INTEGER,&  
                        & PROC_TO_RECEIVE,TAG6, MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFR to process ',proc_to_receive

               IFILTER=IFILTER+KSEC31(3)

             ELSE
               CALL PBWRITE(IUN(1),KBUFR,ILNGTH,IRET)
               IF(IRET.EQ.-1) THEN
                  PRINT*,'WRITE ERROR ON FILE ',COUTFILE(1:K)
                  CALL EXIT(2)
               END IF
               IFILTER=IFILTER+KSEC31(3)
             END IF 
            ELSE
             IF(SIZE > 1) THEN
               PROC_TO_RECEIVE=0
               KBUFL1=1
               CALL MPI_SEND(KBUFL1,1,MPI_INTEGER, PROC_TO_RECEIVE,&  
                            & TAG5,MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFL1 to process ',proc_to_receive
              CALL MPI_SEND(KBUFR,KBUFL1,MPI_INTEGER,&  
                        & PROC_TO_RECEIVE,TAG6, MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFR to process ',proc_to_receive
             END IF

            END IF
!
         ELSE
            IF(SIZE > 1) THEN
              PROC_TO_RECEIVE=0
              KBUFL1=1
              CALL MPI_SEND(KBUFL1,1,MPI_INTEGER, PROC_TO_RECEIVE,&
                         &  TAG5,MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFL1 to process ',proc_to_receive
             CALL MPI_SEND(KBUFR,KBUFL1,MPI_INTEGER,&
                         & PROC_TO_RECEIVE,TAG6, MPI_COMM_WORLD, IERR)
!             print*,'sent KBUFR to process ',proc_to_receive
            END IF
         END IF
!
      END IF
!
      GO TO 200
!
!     -----------------------------------------------------------------
 400  CONTINUE
!
      CALL MPI_FINALIZE(IERR)
!
      END SUBROUTINE DO_BUFR_SCREEN_SMOS

      END
