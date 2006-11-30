/* endian.c */

int is_little_endian()
{
  /* Little/big-endian runtime auto-detection */
  const unsigned int ulbtest = 0x12345678;
  const unsigned char *clbtest = (const unsigned char *)&ulbtest;
  
  if (*clbtest == 0x78) { 
    /* We are on little-endian machine */
    return 1;
  }
  else { 
    /* We are on big-endian machine */
    return 0;
  }
}

int is_big_endian()
{
  return !is_little_endian();
}
