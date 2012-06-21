/* program AsymmetricIntegerTest */
int main()
{
  /*
    REMARK: according to the manpage of abs():
    Trying to take the absolute value  of  the  most  negative
    integer is not defined.
   */

  signed             char int1;
  signed   short     int  int2;
  signed   long      int  int4;
  signed   long long int  int8;

  /* test 1 byte integers */
  int1 = -128;
  printf("int1       = %i\n",int1);
  printf("abs(int1)  = %i\n",abs(int1));
  /* print *,"huge(int1) = ",huge(int1) */

  /* test 2 byte integers */
  int2 = -32768;
  printf("int2       = %i\n",int2);
  printf("abs(int2)  = %i\n",abs(int2));
  /* print *,"huge(int2) = ",huge(int2) */

  /* test 4 byte integers */
  int4 = -2147483648L;
  printf("int4       = %i\n",int4);
  printf("abs(int4)  = %i\n",abs(int4));
  /* print *,"huge(int4) = ",huge(int4) */

  /* test 8 byte integers */
  int8 = -9223372036854775808LL;
  printf("int8       = %Li\n",int8);
  printf("abs(int8)  = %Li\n",abs(int8));
  /* print *,"huge(int8) = ",huge(int8) */


}
