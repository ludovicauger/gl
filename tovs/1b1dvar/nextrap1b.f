C***********************************************************************   
C       ROUTINE NEXTRAP1B CALLED BY DVAR/RADTR TO EXRAPOLATE PROFILE FROM   
C       OF ECMWF MODEL (10mb) TO 0.1mb REQUIRED FOR RADIATIVE TRANSFER M 
C***********************************************************************
C
C       (note MLTV must be supplied increasing in height-lowest first)
C 
        SUBROUTINE NEXTRAP1B(PROFIN,PROFOUT,MLTV )                       
C                                                                     
        REAL PROFIN(*),PROFOUT(*),EMLTV(4),PMLTV(4),                 
     *  MLTV(4),TEXTP(10),PEXTP(10),PDUM(62)   
        LOGICAL LMLTVOK                              
        DATA PMLTV/0.5,1.4,3.2,7.0/                                
        DATA PEXTP/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0/       
C                                                                
        DO 1 I=1,67                                             
        PROFOUT(I)=PROFIN(I)                                   
1       CONTINUE    
C
C       CHECK MLTV ARRAY FOR MISSING DATA
        LMLTVOK=.TRUE.                                         
        DO J=1,4
        IF(MLTV(J).LT.150..OR.MLTV(J).GT.350.) THEN
        LMLTVOK=.FALSE.
        ENDIF
        ENDDO                                         
C 
        IF (LMLTVOK) THEN                                                           
C       REVERSE ORDER OF MLTV ARRAY                         
        DO 5 I=1,4                                         
        EMLTV(I)=MLTV(5-I)                                
5       CONTINUE                                         
C                                                       
C       INTERPOLATE AVAILABLE TEMPERATURES             
        DO 10 IL=3,10                                 
        CALL INTMLT(PMLTV,EMLTV,PEXTP(IL),TEXTP(IL),4)
10      CONTINUE                                     
C       ASSUME VERY SOPHISTICATED LAPSE RATE ABOVE 0.5mb  
        TEXTP(2)=TEXTP(3)-10.0                           
        TEXTP(1)=TEXTP(2)-25.0  
C                                                     
C       ASSIGN VALUES TO REQUIRED PROFILE            
        DO 15 IL=1,10                               
        PROFOUT(IL)=TEXTP(IL)                      
15      CONTINUE 
        
        ELSE

C       PRINT*,'*** REVERTING TO OLD EXTRAPOLATION ***'
        CALL EXTRAP1B(PROFIN,PROFOUT)
     
        ENDIF                                 
C                                                
        RETURN                                  
        END                                    
c                                             
       subroutine intmlt(xj,yj,x,y,n)        
       dimension xj(n),yj(n)                
c      linear ln(P) interpolution          
       do    j=1,n-1                      
       if( (x) .ge. (xj(j)) .and.                    
     *                 (x) .le. (xj(j+1)) ) then    
       grad=(yj(j+1)-yj(j))/(ALOG(xj(j+1))-ALOG(xj(j)))    
       y=grad*( ALOG(x)-ALOG(xj(j)) ) + yj(j)             
       go to 20                                          
       endif                                            
       enddo                                           
       print*,'no levels found '                      
       stop                                          
20     continue                                     
       return                                      
       end                                        
c            
        SUBROUTINE EXTRAP1B(PROFIN,PROFOUT)                                 
C                                                                        
        COMMON/COMEXCOF/D,D0,G                                           
        REAL D(10,18),D0(10),G(10,10)                                 
        REAL PROFIN(*),PROFOUT(*),PIN(62),POUT(62)                                  
        REAL D2(62,62),DOFF(62)                                     
C                                                                  
C               LENGTH OF REQUIRED PROFILE         NC2 (62)       
C               GIVEN PROFILE IS LENGTH            NC1           
C               NUMBER OF PREDICTORS               NDA          
C               NUMBER OF PREDICTANTS              NDB=NC2-NC1 
C                                                             
C       IND1(NC1) CONTAINS INDICES OF KNOWN PROFILE ELEMENTS 
          INTEGER IND1(52)                                  
C       INDA(NDA) CONTAINS INDICES OF PREDICTORS           
          INTEGER INDA(18)                                
C       INDB(NDB) CONTAINS INDICES OF PREDICTANTS        
          INTEGER INDB(10)                              
C                                                     
        DATA IND1/11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,            
     *26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,        
     *46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62/                
        DATA INDA/11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,         
     *26,27,28/                                                        
        DATA INDB/1,2,3,4,5,6,7,8,9,10/                               
C                                                                    
        DATA NC2/62/,NC1/52/,NDA/18/,NDB/10/                        
C                                                                 
C         INITIALISE 
      D2(:,:)=0.0                                         
      DOFF(:)=0.0 
      POUT(:)=0.0              
        DO J=1,62
        PIN(J)=PROFIN(J)                        
        ENDDO                        
C                                                     
C               CONSTRUCT D2                         
        DO 2 I=1,NC1                                
            D2(IND1(I),IND1(I))=1.                 
            DOFF(IND1(I))=0.                      
2       CONTINUE                                                           
        DO 3 I=1,NDA                                                      
            DO 3 J=1,NDB                                                 
                D2(INDB(J),INDA(I))=D(J,I)                              
                D2(INDA(I),INDB(J))=D(J,I)                             
3       CONTINUE                                                      
        DO 4 I=1,NDB                                                 
            DOFF(INDB(I))=D0(I)                                     
4       CONTINUE                                                   
C               D2 NOW CONTAINS   @ I  D-TRANS !                  
C                                 @ D     0    !                 
C                                                              
C         INTERPOLATE/EXTRAPOLATE ALL OTHER LEVELS            
        CALL DMPROD(D2,PIN,POUT,NC2,NC2,1)             
        CALL DMADD(POUT,DOFF,NC2,1)    
          DO J=1,62
          PROFOUT(J)=POUT(J)
          ENDDO
                  
C                                                          
        RETURN                                            
        END                                              
