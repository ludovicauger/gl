      SUBROUTINE OSCAT_READ_BUFR(IU_BUFR,LEND,LBUCK)
C
C**** *OSCAT_READ_BUFR*
C
C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       05/05/10
C
C     MODIFICATIONS.
C     --------------
C         G. DE CHIARA      *ECMWF*       19/04/11
C            Adaption to OSCAT L2B BUFR products
C 
C 
      USE BUFR_DIMS
      USE OSCAT_BUFR
      
      IMPLICIT NONE
C
      INTEGER  :: IU_BUFR,KSUB
      LOGICAL  :: LEND,CHECK,LBUCK
      INTEGER  :: K,APPO,APPO2,J,MANT
      INTEGER  :: BUFRINDEX(4),VBUFRINDEX(5),LLBUFRINDEX
      INTEGER  :: IRET,IADD,IVAL,NOBS,NBEAM
     
C
C   ------------------------------------------------------------------
C
      

      MANT=AANT

      LEND  =.FALSE.
      IF (ISUB==0) THEN
      
        CALL RDBUFR(IU_BUFR,IRET)

        IF (IRET==1) THEN ! end of BUFR file
           
           DO K=1,NVALS
                DO J=1,MANT
                   BVALS(K,J)=RVIND
                ENDDO
           ENDDO        
           LEND=.TRUE.
          
           RETURN
        ENDIF
        IMESSAGE=IMESSAGE+1

C   -   Get position of descriptors inside the BUFR subset & CHECK BUFR STRUCTURE
       LBUCK=.FALSE. 
        DO IVAL=1,NVALS-2 !UPDATE IN CASE OF OSCAT_BUFR MODIFIED
                                
          CALL FIND_BUFRINDEX(IDESC(IVAL),NOBS,VBUFRINDEX)
                     
          IF ((IVAL == JSEC) .AND. (VBUFRINDEX(1) == 14)) THEN
              IF (NOBS>1) VBUFRINDEX(2:NOBS)=0
          ENDIF        
                          
          IF ((IVAL == JLAT) .OR. (IVAL == JLON)) THEN
             IF (NOBS == 5) THEN 
                  LLBUFRINDEX=VBUFRINDEX(1)
                  BUFRINDEX=VBUFRINDEX(2:5)       
             ELSE 
               WRITE(*,*) 'WRONG BUFR FORMAT-NOT ENOUGH LAT/LON FIELDS'
             ENDIF
          ELSE
              BUFRINDEX=VBUFRINDEX(1:4)   
          ENDIF 
         
          DO K=1,AANT
              IF (IVAL == JLAT) THEN
                !Put the first Lat into the Node Lat field and the following 
                !four Lat values into the antenna Lat fields
                IBPOS(IVAL,1)= LLBUFRINDEX
                
          !Update if oscat_bufr is modified ########
                IBPOS(NVALS-1,K)=BUFRINDEX(K)  
              ELSEIF (IVAL == JLON) THEN
                !Put the first Lon value into the Node Lon field and the following 
                !four Lon values into the antenna Lon fields
                IBPOS(IVAL,1) = LLBUFRINDEX
                
          !Update if oscat_bufr is modified ########
                IBPOS(NVALS,K)=BUFRINDEX(K)  
              ELSE 
                IBPOS(IVAL,K)= BUFRINDEX(K)
              ENDIF           
          ENDDO

          
C   -     Perform checks on the position of BUFR fields
          
          IF ((IVAL == JTB) .AND. (NOBS /= 2 )) THEN
             !WRITE(*,*) 'BUFR FIELDS PROBLEMS 1'
             LBUCK=.TRUE.            
          ENDIF
          IF ((IVAL >= JSIG) .AND. (IVAL <= JOFLS) 
     &        .AND. (NOBS /= 4 )) THEN
             !WRITE(*,*) 'BUFR FIELDS PROBLEMS 2'
             LBUCK=.TRUE.
          ENDIF
          IF ((IVAL >= JINFO) .AND. (NOBS > 1 )) THEN
             !WRITE(*,*) 'BUFR FIELDS PROBLEMS 3'
             LBUCK=.TRUE.
          ENDIF   
        ENDDO
        
C    -   Check BUFR fields positions    
                
          
        IF (( IBPOS(JSIG,1)-IBPOS(JINFO,1)) /= 7 ) LBUCK=.TRUE. 
        IF (( IBPOS(JSIG,2)-IBPOS(JOUFO,1)) /= 7 ) LBUCK=.TRUE.         
        IF (( IBPOS(JSIG,3)-IBPOS(JINAF,1)) /= 7 ) LBUCK=.TRUE.
        IF (( IBPOS(JSIG,4)-IBPOS(JOUAF,1)) /= 7 ) LBUCK=.TRUE. 
                
        IF (IBPOS(JOUFO,1)-IBPOS(JINFO,1) /= 15) LBUCK=.TRUE. 
        IF (IBPOS(JINAF,1)-IBPOS(JOUFO,1) /= 15) LBUCK=.TRUE.           
        IF (IBPOS(JOUAF,1)-IBPOS(JINAF,1) /= 15) LBUCK=.TRUE.    
                 
      ENDIF
      ISUB=ISUB+1
      
C   - Read data
      IADD=(ISUB-1)*NVDIM1
      
      IF (.NOT.LBUCK) THEN
       DO IVAL=1,NVALS
            DO NBEAM=1,MANT
               IF (IBPOS(IVAL,NBEAM) /= 0) THEN
                   BVALS(IVAL,NBEAM)=VALUES(IADD+IBPOS(IVAL,NBEAM))
               ENDIF
            ENDDO
        ENDDO
              
C   - Replicate the common values for the 4 antennas
         
         DO IVAL=1,JNSOL  
              BVALS(IVAL,2) =  BVALS(IVAL,1)
              BVALS(IVAL,3) =  BVALS(IVAL,1)
              BVALS(IVAL,4) =  BVALS(IVAL,1)
         ENDDO 
             
         BVALS(JTB,3)=BVALS(JTB,1)  ! TB
         BVALS(JTB,4)=BVALS(JTB,2)  ! TB
       
      ENDIF           
      
      ISUB=MOD(ISUB,NSEC3(3))

      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE RDBUFR(KUNIT,KERR)

      USE BUFR_DIMS

      IMPLICIT NONE

      INTEGER KUNIT, KERR
      INTEGER ISTATUS,NVDIM2,KTDEXL,KBUFH
C
C-----------------------------------------------------------------
C
      ISTATUS=0
      CALL PBBUFR(KUNIT,KBUFF,JBUFL*8,KBUFL,ISTATUS)

C     TREAT READING ERRORS
C
      KERR=0
      IF(ISTATUS==-2) STOP 'FILE HANDLING PROBLEM'
      IF(ISTATUS==-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
      IF(ISTATUS==-1) KERR=1        ! END OF FILE

      IF (KERR.NE.0) RETURN

C     DECODE DATA
C
      KBUFH=KBUFL/4+1
      CALL BUS012(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,ISTATUS)
      IF(ISTATUS.NE.0)   KERR=3    ! DECODING ERROR

      NVDIM2=NSUP(6)
      NVDIM1=MIN(JPELEM,JPVALS/NVDIM2)

      ISTATUS=0
      CALL BUFREX(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,NSEC3,NSEC4,
     &     NVDIM1,CNAMES,CUNITS,JPVALS,VALUES,CVALS,ISTATUS)

      IF (ISTATUS.NE.0)  KERR=3    ! DECODING ERROR

      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,ISTATUS)
C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE FIND_BUFRINDEX(IDESCR,NOBS,VBUFRINDEX)
      
      !USE OSCAT_READ_BUFR
      USE BUFR_DIMS, ONLY : NSUP,KTDEXP
      IMPLICIT NONE
    
      INTEGER :: IDESCR,I
      INTEGER :: NOBS
      INTEGER, DIMENSION(5)  :: VBUFRINDEX
      
      
      VBUFRINDEX(1:5)=0
      NOBS=0
      
      
      DO I=1,NSUP(5)
              IF(KTDEXP(I) == IDESCR) THEN
                  NOBS = NOBS+1
                  VBUFRINDEX(NOBS)=I
              ENDIF 
      ENDDO
      !WRITE(*,*) VBUFRINDEX
            
      IF (NOBS>5) THEN
                WRITE(*,*) 'Maximum number of antenna exceeded: ',NOBS
      ENDIF
 
      END 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      
   


