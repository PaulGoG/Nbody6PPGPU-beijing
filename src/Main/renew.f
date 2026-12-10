      SUBROUTINE RENEW(I,NP,LISTM)
*
*
*       Re-activation of dormant KS binary.
*       -----------------------------------
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
      INTEGER  LISTM(*)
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
*       Estimate consistent unperturbed interval.
      CALL TPERT(IPAIR,GMIN,DT)
*
*       Specify unperturbed motion (subject to DT > 0).
      K = 1 + INT(0.5D0*DT/TK)
      K = MAX(K,1)
      STEP(I1) = FLOAT(K)*TK
*
*       Obtain coordinates & velocities of unperturbed binary.
      CALL RESOLV(IPAIR,1)
*
*       Copy the NP bodies of LISTM to JPERT for routine NBPOT: the global
*       indices of all chain members at a termination (the pair's own c.m.
*       among them is skipped in NBPOT); the c.m. body of the remaining
*       chain, and a body released with the pair, when it leaves a chain
*       (REDUCE). The caller's list is its own: JLIST is no member list in
*       CHTERM once FCLOSE has taken its first entries, nor in REDUCE.
      DO 1 L = 1,NP
          JPERT(L) = LISTM(L)
    1 CONTINUE
*
*       Evaluate potential energy with respect to inner components.
      JL1 = JLIST(1)
      JL2 = JLIST(2)
      JLIST(1) = I1
      JLIST(2) = I2
      CALL NBPOT(2,NP,POT1)
*
*       Include interaction of inner c.m. & other members to give net effect.
      JLIST(1) = I
      CALL NBPOT(1,NP,POT2)
*       Leave the caller's list as it was (CHTERM renews several pairs).
      JLIST(1) = JL1
      JLIST(2) = JL2
      DPHI = POT1 - POT2
*
*       Form new KS polynomials if nearest perturber is significant (> GMIN).
      IF (DT.LT.0.0) THEN
          CALL KSLIST(IPAIR)
          CALL KSPOLY(IPAIR,1)
      END IF
*
*       An unperturbed pair is a point mass for ENERGY (PHICOR resolves a
*       pair against its perturbers only): no correction is booked for it.
      IF (LIST(1,I1).EQ.0) DPHI = 0.0D0
*
*       Subtract binding energy from temporary save in ECOLL.
      EB = BODY(I1)*BODY(I2)*H(IPAIR)/BODY(I)
      ECOLL = ECOLL - EB + DPHI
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
