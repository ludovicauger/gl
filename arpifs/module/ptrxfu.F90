MODULE PTRXFU


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------

!*    DIAGNOSTICS DE FLUX INSTANTANES

INTEGER_M :: MXTRDU  !   FLUX GWD DE U                                     
INTEGER_M :: MXTRDV  !               V                                     
INTEGER_M :: MXTRCU  !   FLUX CONVECTIF DE U                               
INTEGER_M :: MXTRCV  !                     V                               
INTEGER_M :: MXDICQ  !                     Q                               
INTEGER_M :: MXDICS  !                     CP.T                            
INTEGER_M :: MXTRTU  !   FLUX TURBULENT DE U                               
INTEGER_M :: MXTRTV  !                     V                               
INTEGER_M :: MXDITQ  !                     Q                               
INTEGER_M :: MXDITS  !                     CP.T                            
INTEGER_M :: MXPLCL  ! PLUIE CONVECTIVE                                    
INTEGER_M :: MXPLSL  ! PLUIE STRATIFORME                                   
INTEGER_M :: MXPLCN  ! NEIGE CONVECTIVE                                    
INTEGER_M :: MXPLSN  ! NEIGE STRATIFORME                                   
INTEGER_M :: MXRSO   ! FLUX RAYONNEMENT SOLAIRE                            
INTEGER_M :: MXRTH   ! FLUX RAYONNEMENT TERRESTRE                          
INTEGER_M :: MXNEB   ! NEBULOSITE DE ARANEB                                
INTEGER_M :: MXNEBT  ! NEBULOSITE TOTALE                                   
INTEGER_M :: MXTS    ! TEMPERATURE DE SURFACE                              
INTEGER_M :: MXTP    ! TEMPERATURE MINIMALE A 2M                           
INTEGER_M :: MXWS    ! TEMPERATURE MAXIMALE A 2M                           
INTEGER_M :: MXWP    ! TEMPERATURE PROFONDE                                
INTEGER_M :: MXSNS   ! RESERVOIR D'EAU DE SURFACE                          
INTEGER_M :: MXUCLS  ! RESERVOIR D'EAU PROFOND                             
INTEGER_M :: MXVCLS  ! NEIGE AU SOL                                        
INTEGER_M :: MXTCLS  ! U 10M                                               
INTEGER_M :: MXQCLS  ! V 10M                                               
INTEGER_M :: MXRHCLS ! T 2M                                                
INTEGER_M :: MXPHIFB ! Q 2M                                                
INTEGER_M :: MXUB    ! HUMIDITE RELATIVE 2M                                
INTEGER_M :: MXVB    ! GEOPOTENTIEL NIVEAU DU BAS                          
INTEGER_M :: MXTB    ! U NIVEAU DU BAS                                     
INTEGER_M :: MXQB    ! V NIVEAU DU BAS                                     
INTEGER_M :: MXTN    ! T NIVEAU DU BAS                                     
INTEGER_M :: MXTX    ! Q NIVEAU DU BAS                                     
INTEGER_M :: MXNBCON ! CONVECTIVE CLOUDINESS                               
INTEGER_M :: MXNBHAU ! HIGH STAGE CLOUDINESS                               
INTEGER_M :: MXNBMOY ! MEAN STAGE CLOUDINESS                               
INTEGER_M :: MXNBBAS ! LOW  STAGE CLOUDINESS                               
INTEGER_M :: MXFONTE ! FLUX DE FONTE DE LA NEIGE                           
INTEGER_M :: MXFCHSP ! FLUX DE CHALEUR DANS LE SOL                         
INTEGER_M :: MXFLWSP ! FLUX D'EAU DANS LE SOL                              
INTEGER_M :: MXFEVL  ! FLUX D'EVAPORATION (EAU)                            
INTEGER_M :: MXRUISP ! RUISSELLEMENT DU RESERVOIR PROFOND                  
INTEGER_M :: MXRUISS ! RUISSELLEMENT DU RESERVOIR SUPERFICIEL              
INTEGER_M :: MXFEVV  ! FLUX D'EVAPOTRANSPIRATION                 (si LSOLV)
INTEGER_M :: MXFTR   ! FLUX DE TRANSPIRATION                     (si LSOLV)
INTEGER_M :: MXRUISL ! RUISSELLEMENT DU RESERVOIR D'INTERCEPTION (si LSOLV)
INTEGER_M :: MXCAPE  ! Convective available potential energy
INTEGER_M :: MXMOCON ! Moinsture convergence
INTEGER_M :: MXGCLP  ! Height (as a geopotential) of the PBL out of the model
INTEGER_M :: MXGUST  ! Gusts out of the model
INTEGER_M :: MXUGST  ! U-momentum of gusts out of the model
INTEGER_M :: MXVGST  ! V-momentum of gusts out of the model

!     -----------------------------------------------------------------
END MODULE PTRXFU
