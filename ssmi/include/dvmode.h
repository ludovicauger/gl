C common dvmode.h
C 1DVAR mode. 0: passive mode (computation stop after first call to 
C                              routine simul)
C             1: active mode (1dvar is performed)
C             2: 1dvar mode switched off (only regression computation)
C
       INTEGER MODEDV
       COMMON /DVMODE/ MODEDV
C       
