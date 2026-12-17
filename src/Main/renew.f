      SUBROUTINE RENEW(I)
*
*
*       Re-activation of dormant KS binary.
*       -----------------------------------
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
*
*
*       Restore masses of binary components and initialize time.
      IPAIR = I - N
      I1 = 2*IPAIR - 1
      I2 = I1 + 1
*       Component masses from the dormant-pair registry (BODYC(9:10) hold
*       the last registered pair only).
      CALL CHDORMR(NAME(I),B1,B2,IFOUND)
      IF (IFOUND.GT.0) THEN
          BODY(I1) = B1
          BODY(I2) = B2
      ELSE
          BODY(I1) = BODYC(9)
          BODY(I2) = BODYC(10)
      END IF
      T0(I1) = TIME
*
*       Specify semi-major axis and Kepler period.
      SEMI = -0.5D0*BODY(I)/H(IPAIR)
      TK = TWOPI*SEMI*SQRT(SEMI/BODY(I))
*
*       Estimate consistent unperturbed interval (the nearest body of the
*       c.m. dates from before the chain: none is given to TPERT).
      IMINR(I) = 0
      CALL TPERT(IPAIR,GMIN,DT)
*       TPERT then returns the step of the c.m., which every caller has
*       set by FPOLY2 (the ghost marker 2*DTK(1) stands before that).
*
*       Specify unperturbed motion (subject to DT > 0).
      K = 1 + INT(MIN(0.5D0*DT/TK,1.0D+09))
      K = MAX(K,1)
*       A body can be inside the limit already, as when the tide on the pair
*       ended the chain: the interval is then cut to the step of the c.m.,
*       so that UNPERT tests the pair after that step (within one period
*       such a body came from 7 to 2.6 semi-major axes). A step longer than
*       the interval leaves it as it is. KSLIST changes STEP(I1).
      CALL KSLIST(IPAIR)
      STEP(I1) = FLOAT(K)*TK
      IF (LIST(1,I1).GT.0) THEN
          STEP(I1) = MIN(STEP(I1),STEP(I))
          K = 0
      END IF
      LIST(1,I1) = 0
*
*       Obtain coordinates & velocities of unperturbed binary.
      CALL RESOLV(IPAIR,1)
*
*       The pair starts unperturbed (TPERT returns DT >= 0). No potential
*       correction is booked here: when the pair becomes perturbed, UNPERT
*       books the potential of the components against that of the c.m.
*       over the new perturbers (EMERGE). The sum that stood here, over
*       "all chain members" in JLIST(1..NCH), counted the members that
*       become perturbers a second time, and JLIST held the members neither
*       in REDUCE nor, after FCLOSE, in CHTERM (a dummy entry NTOT + 1
*       there let NBPOT predict a body that does not exist).
      DPHI = 0.0D0
*
*       Subtract binding energy from temporary save in ECOLL.
      EB = BODY(I1)*BODY(I2)*H(IPAIR)/BODY(I)
      ECOLL = ECOLL - EB
*
      IF (rank.eq.0.and.KZ(30).GT.1) THEN
          WRITE (6,5)  IPAIR, EB, R(IPAIR), GAMMA(IPAIR), DPHI, K
    5     FORMAT (' RENEW:    KS =',I3,'  EB =',F8.2,'  R =',1P,E8.1,
     &            '  G =',E8.1,'  DPHI =',E8.1,'  DT/TK =',0P,I4)
      END IF
*
      RETURN
*
      END
