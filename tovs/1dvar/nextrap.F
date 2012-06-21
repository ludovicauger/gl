C***********************************************************************   
C       ROUTINE NEXTRAP CALLED BY DVAR/RADTR TO EXRAPOLATE PROFILE FROM   
C       OF ECMWF MODEL (10mb) TO 0.1mb REQUIRED FOR RADIATIVE TRANSFER M 
C***********************************************************************
C
C       (note MLTV must be supplied increasing in height-lowest first)
C 
        SUBROUTINE NEXTRAP(PROFIN,PROFOUT,MLTV )                       
C                                                                     
        REAL PROFIN(*),PROFOUT(*),EMLTV(4),PMLTV(4),                 
     *  MLTV(4),TEXTP(10),PEXTP(10)                                 
        DATA PMLTV/0.5,1.4,3.2,7.0/                                
        DATA PEXTP/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0/       
C                                                                
        DO 1 I=1,67                                             
        PROFOUT(I)=PROFIN(I)                                   
1       CONTINUE                                              
C                                                            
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
