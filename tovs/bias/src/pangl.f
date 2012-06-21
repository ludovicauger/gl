      SUBROUTINE DISTX(RRLAT,RRLON,PLAT,PLON,DIST,znar)
      DATA Z/0.017453292/,R/6371./,PI/3.14159/,H/35800./
      RLAT=RRLAT*Z                                                      
      RLON=RRLON*Z                                                      
      PLAT=PLAT*Z                                                       
      PLON=PLON*Z                                                       
      CRLAT=COS(RLAT)                                                   
      CRLON=COS(RLON)                                                   
      SRLAT=SIN(RLAT)                                                   
      SRLON=SIN(RLON)                                                   
      CPLAT=COS(PLAT)                                                   
      CPLON=COS(PLON)                                                   
      SPLAT=SIN(PLAT)                                                   
      SPLON=SIN(PLON)                                                   
      XX=CPLAT*CPLON-CRLAT*CRLON                                        
      YY=CPLAT*SPLON-CRLAT*SRLON                                        
      ZZ=SPLAT-SRLAT                                                    
      DIST=SQRT(XX*XX+YY*YY+ZZ*ZZ)                                      
      ARCL=2.*ASIN(DIST/2.)                                           
      DIST=(ARCL)*R                                              
      RANG=360.*DIST/( 2*PI*R)
      s=sqrt(r**2+(r+h)**2-2*r*(r+h)*cos(rang*z))
c     print * ,'dist ',dist
c     print * ,' s ',s
      znar=asin(r*sin(rang*z)/s)
      znar=znar/z
      RETURN                                                            
      END        
