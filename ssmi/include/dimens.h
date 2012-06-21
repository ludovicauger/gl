C Common dim.h
C     JPFIXL: number of fixed levels
C     JPNXQ: number of level for Q retrieval
C     JPNXSC: number of scalar (Windsp,Liquid content)
C     JPNX: length of X (control variable)
C     JPTOPQ: First level to be retrieved for specif. hum.
C     JPBOTQ: Last level to be retrieved for specif. hum.
C     JPCHAN: Number of SSM/I channels
C     JNPF: Number of profile vectors
C
      INTEGER JPFIXL,JPNX,JPNXQ,JPNXSC,JPTOPQ,JPBOTQ,JPCHAN
      INTEGER JNPF
C
      PARAMETER ( JPFIXL=40 )
      PARAMETER ( JPNXQ=15 )
      PARAMETER ( JPBOTQ=JPFIXL,JPTOPQ=JPBOTQ-JPNXQ+1)
      PARAMETER ( JPNXSC= 2 )
      PARAMETER ( JPNX=JPNXQ+JPNXSC)
      PARAMETER ( JPCHAN=9 )
      PARAMETER ( JNPF=1 )
C
