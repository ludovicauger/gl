C
C          Hashing computation for memory manager
C          based on character string J of length 8 (ASCII)
C          and integer K (between 1 and 99)
C
C         Characters are merged using exclusive or (IA)
C         to give the storage order:
C         (1,5) (2,6) (3,7) (4,8)   as a 32 bit pattern.
C         This is reduced to a 16 bit number by another SHIFTR and XOR
C         and the lower 3 bits of K are merged
C         to give an address < 65536 .
C
      IA(J)=SHIFTR(J,28).XOR.J
      IHASH(J,K)=CSMG((SHIFTR(IA(J),17).XOR.IA(J)),K,X'FFF8')
