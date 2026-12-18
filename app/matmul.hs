{-# LANGUAGE DataKinds #-}
{-# LANGUAGE ForeignFunctionInterface #-}
{-# LANGUAGE LambdaCase #-}
{-# LANGUAGE ScopedTypeVariables #-}
{-# LANGUAGE TypeApplications #-}

-- | Two witnesses over one optimised target.
--
-- With no arguments: the accepted #696 same-process matched pair, the 'Square'
-- 'NHM.Multiplicative' instance versus direct 'F.mult' at n=8/16/32.
--
-- With @--ceiling@: this machine's matmul ceiling. Direct scalar loop,
-- 'Square', direct 'F.mult', 'matMulD' forward, and Apple Accelerate
-- @cblas_dgemm@/@cblas_sgemm@ at n=8 through 512, reported as GFLOPS with raw
-- samples, exact checksums, and per-arm verification against the direct loop.
-- @--blas@ restricts the same study to the Accelerate arms, which is the quick
-- way to re-run it under a different @VECLIB_MAXIMUM_THREADS@.
--
-- Run the optimised witness with RTS allocation statistics:
--
-- @cabal run circuits-mat-matmul -- +RTS -T -RTS@
--
-- An optional size filter follows the mode, e.g. @--ceiling 8,32,128@, and an
-- optional measured-run count after that, e.g. @--blas 512 200@. A single arm
-- name may follow the run count, e.g. @--ceiling 128 5 square@: one arm in one
-- process makes @+RTS -s@ report that arm's own mutator and GC time.
module Main where

import Circuit.Diff (runDiff)
import Circuit.Diff.Array (matMulD)
import Circuit.Mat.Square (Square)
import Circuit.Meter (Bytes (..), Nanos (..), nShot, timeSpaceIO, warmupClock, warmupPayload)
import Circuit.Stats.Quantiles (exactQuantiles)
import Control.Exception (evaluate)
import Control.Monad (forM_, unless, void, when)
import Data.Foldable (toList)
import Data.IORef (IORef, modifyIORef', newIORef, readIORef, writeIORef)
import Data.List (foldl', intercalate)
import Data.Maybe (fromMaybe)
import Data.Proxy (Proxy (..))
import Foreign.C.Types (CDouble (..), CFloat (..), CInt (..), CULLong (..))
import Foreign.ForeignPtr (ForeignPtr, mallocForeignPtrArray, mallocForeignPtrBytes, withForeignPtr)
import Foreign.Marshal.Array (peekArray, pokeArray)
import Foreign.Ptr (Ptr, castPtr)
import Foreign.Storable (peekElemOff, pokeElemOff)
import GHC.Conc (getNumCapabilities)
import GHC.Stats (getRTSStatsEnabled)
import GHC.TypeNats (KnownNat, natVal)
import NumHask.Array.Fixed qualified as F
import NumHask.Array.Shape (KnownNats)
import NumHask.Algebra.Multiplicative qualified as NHM
import Numeric.Natural (Natural)
import System.Environment (getArgs, lookupEnv)
import System.Exit (exitFailure)
import System.IO (BufferMode (..), hSetBuffering, stdout)
import System.IO.Unsafe (unsafePerformIO)
import System.Info (compilerVersion)
import Text.Printf (printf)

-- ---------------------------------------------------------------------------
-- #696 matched pair (default mode, unchanged contract)
-- ---------------------------------------------------------------------------

runs :: Int
runs = 12

payloadWarmups :: Int
payloadWarmups = 3

clockWarmups :: Int
clockWarmups = 100

data Forcing = WHNF | NF

forcingName :: Forcing -> String
forcingName WHNF = "WHNF result constructor only"
forcingName NF = "NF every primal Double"

data Arm = SquareArm | DirectArm

armName :: Arm -> String
armName SquareArm = "Square (*)"
armName DirectArm = "direct NumHask.Array.Fixed.mult"

data Input n = Input (Square n Double) (Square n Double)

two :: (Int -> Int -> a) -> [Int] -> a
two f [i, j] = f i j
two _ _ = error "matmul witness: expected a rank-two index"

matrix :: forall n. (KnownNat n) => (Int -> Int -> Double) -> Square n Double
matrix f = F.unsafeTabulate (two f)

-- | Exact binary fractions keep the independent reference comparison exact.
inputN :: forall n. (KnownNat n) => Input n
inputN = Input a b
  where
    a = matrix $ \i j -> fromIntegral ((i + 2 * j) `mod` 7 - 3) / 4
    b = matrix $ \i j -> fromIntegral ((2 * i + j) `mod` 5 - 2) / 2

-- | The actual circuits-mat Square multiplication instance. NOINLINE keeps
-- shared inputs from turning repeated measurements into one shared output.
squareKernel :: forall n. (KnownNat n) => Input n -> Square n Double
squareKernel (Input a b) = a NHM.* b
{-# NOINLINE squareKernel #-}

-- | Direct NumHask.Array.Fixed multiplication under the same input and forcing
-- contract. NOINLINE matches the Square arm and prevents output sharing.
directKernel :: forall n. (KnownNat n, KnownNats '[n, n]) => Input n -> Square n Double
directKernel (Input a b) = F.mult a b
{-# NOINLINE directKernel #-}

kernelFor :: forall n. (KnownNat n, KnownNats '[n, n]) => Arm -> Input n -> Square n Double
kernelFor SquareArm = squareKernel
kernelFor DirectArm = directKernel

-- | Independent direct-loop reference for Y = AB. This uses neither Square
-- multiplication nor the NumHask.Array matrix multiplier.
reference :: forall n. (KnownNat n) => Input n -> Square n Double
reference (Input a b) = matrix $ \i j ->
  sum [a `F.unsafeIndex` [i, k] * b `F.unsafeIndex` [k, j] | k <- [0 .. n - 1]]
  where
    n = fromIntegral (natVal (Proxy @n))

forceArray :: Square n Double -> ()
forceArray = foldl' (\() x -> x `seq` ()) ()

forceInput :: Input n -> ()
forceInput (Input a b) = forceArray a `seq` forceArray b

evaluateResult :: Forcing -> Square n Double -> IO (Square n Double)
evaluateResult WHNF result = evaluate result
evaluateResult NF result = evaluate (forceArray result) >> pure result

sumArray :: Square n Double -> Double
sumArray = foldl' (+) 0

sameResult :: Square n Double -> Square n Double -> Bool
sameResult actual expected = toList actual == toList expected

contractChecksum :: Natural -> Maybe Double
contractChecksum 8 = Just 1.5
contractChecksum 16 = Just (-0.125)
contractChecksum 32 = Just 0.75
contractChecksum _ = Nothing

printSamples :: [(Nanos, Bytes)] -> IO ()
printSamples samples = do
  putStrLn "raw samples (index, elapsed_ns, allocated_bytes):"
  mapM_ printOne (zip [1 :: Int ..] samples)
  case (exactQuantiles [0.1, 0.5, 0.9] (map fst samples), exactQuantiles [0.1, 0.5, 0.9] (map snd samples)) of
    (Just times, Just allocations) -> do
      putStrLn $ "exact p10/p50/p90 elapsed_ns: " <> show (map unNanos times)
      putStrLn $ "exact p10/p50/p90 allocated_bytes: " <> show (map unBytes allocations)
    _ -> error "matmul witness: empty samples"
  where
    printOne (i, (time, allocation)) =
      putStrLn $ "  " <> show i <> " " <> show (unNanos time) <> " " <> show (unBytes allocation)

measureArm :: forall n. (KnownNat n, KnownNats '[n, n]) => Input n -> Square n Double -> Forcing -> Arm -> IO ()
measureArm input expected forcing arm = do
  let action = evaluateResult forcing . kernelFor @n arm
  putStrLn $ "arm=" <> armName arm <> "; forcing=" <> forcingName forcing
  putStrLn $ "runs=" <> show runs <> "; payload warmups=" <> show payloadWarmups <> "; clock warmups=" <> show clockWarmups
  warmupClock clockWarmups
  warmupPayload payloadWarmups action input
  measured <- nShot runs (timeSpaceIO action) input
  case measured of
    Nothing -> do
      putStrLn "FAIL: no samples"
      exitFailure
    Just (samples, actual) -> do
      let actualChecksum = sumArray actual
          independentChecksum = sumArray expected
      expectedChecksum <- case contractChecksum (natVal (Proxy @n)) of
        Just value -> pure value
        Nothing -> error "matmul witness: unsupported size"
      putStrLn $ "checksum (sum Y): " <> show actualChecksum
      putStrLn $ "independent checksum: " <> show independentChecksum
      putStrLn $ "contract checksum: " <> show expectedChecksum
      if sameResult actual expected && actualChecksum == expectedChecksum && independentChecksum == expectedChecksum
        then putStrLn "PASS: every primal element equals the direct-loop reference and the checksum matches the contract"
        else do
          putStrLn "FAIL: kernel disagrees with the direct-loop reference or contract checksum"
          exitFailure
      printSamples samples

measurePair :: forall n. (KnownNat n, KnownNats '[n, n]) => Proxy n -> Forcing -> IO ()
measurePair Proxy forcing = do
  let input = inputN @n
      expected = reference input
      n = natVal (Proxy @n)
  _ <- evaluate (forceInput input)
  _ <- evaluate (forceArray expected)
  putStrLn $ "\nmatched pair n=" <> show n <> "; input elements=" <> show (n * n) <> "; order=Square/direct"
  measureArm @n input expected forcing SquareArm
  measureArm @n input expected forcing DirectArm

pairMain :: IO ()
pairMain = do
  putStrLn "circuits-mat same-process Square/direct forward multiplication matched pair"
  putStrLn "generation: A(i,j)=((i+2j) mod 7 - 3)/4; B(i,j)=((2i+j) mod 5 - 2)/2"
  putStrLn "within each size/mode pair, both arms share pre-forced input arrays and the independent reference; each pair deterministically regenerates its input"
  putStrLn "timing is continuous: later intervals include inter-commit runner work; allocation is raw RTS delta, not isolated workload attribution"
  measurePair @8 Proxy WHNF
  measurePair @8 Proxy NF
  measurePair @16 Proxy WHNF
  measurePair @16 Proxy NF
  measurePair @32 Proxy WHNF
  measurePair @32 Proxy NF

-- ---------------------------------------------------------------------------
-- ceiling study: the same product against Accelerate and against the clock
-- ---------------------------------------------------------------------------

-- | An arm is one implementation of Y = AB, measured under one contract.
data CeilArm
  = CeilLoop
  | CeilSquare
  | CeilNumHaskArray
  | CeilMatMulD
  | CeilDgemm
  | CeilSgemm
  | CeilUnboxed
  | CeilUnboxedKj
  deriving (Eq)

ceilArmName :: CeilArm -> String
ceilArmName CeilLoop = "direct-loop"
ceilArmName CeilSquare = "square"
ceilArmName CeilNumHaskArray = "numhask-array-fixed"
ceilArmName CeilMatMulD = "matMulD-fwd"
ceilArmName CeilDgemm = "accelerate-dgemm"
ceilArmName CeilSgemm = "accelerate-sgemm"
ceilArmName CeilUnboxed = "unboxed-loop"
ceilArmName CeilUnboxedKj = "unboxed-ikj"

isBlas :: CeilArm -> Bool
isBlas CeilDgemm = True
isBlas CeilSgemm = True
isBlas _ = False

-- | The 'CeilUnboxed' control is not one of the four library arms: it is the
-- same naive loop over contiguous unboxed buffers, so it isolates the cost of
-- the boxed 'F.Array' representation from the arithmetic. 'CeilUnboxedKj'
-- isolates loop order on top of that.
ceilArms :: [CeilArm]
ceilArms = [CeilLoop, CeilSquare, CeilNumHaskArray, CeilMatMulD, CeilUnboxed, CeilUnboxedKj, CeilDgemm, CeilSgemm]

blasArms :: [CeilArm]
blasArms = filter isBlas ceilArms

-- | The arms that stay inside this host's memory at every requested size: the
-- two unboxed loops and the two BLAS calls. Used for n>=256, where one boxed
-- call allocates more than the machine has.
controlsArms :: [CeilArm]
controlsArms = [CeilUnboxed, CeilUnboxedKj, CeilDgemm, CeilSgemm]

-- | Measured-run override from the third CLI argument, e.g.
-- @--blas 512 200@. A ceiling is a minimum, so on a shared box the useful
-- statistic is the min over many short samples: 200 three-millisecond calls
-- will land in a quiet window, three will not. Zero keeps the default counts.
{-# NOINLINE runsOverride #-}
runsOverride :: IORef Int
runsOverride = unsafePerformIO (newIORef 0)

-- | Arm selection from the fourth CLI argument, e.g. @--ceiling 128 5 square@.
-- One arm in one process makes the RTS summary attributable: @+RTS -s@ then
-- reports that arm's own mutator and GC time instead of a whole run's.
{-# NOINLINE armOverride #-}
armOverride :: IORef (Maybe String)
armOverride = unsafePerformIO (newIORef Nothing)

samplesFor :: CeilArm -> Int -> IO (Int, Int)
samplesFor arm n = do
  override <- readIORef runsOverride
  pure $
    if override > 0
      then (override, 1)
      else defaultSamples arm n

-- | Samples and payload warmups by arm and size. The discipline (pre-forced
-- input, clock warmup, payload warmup, measured runs) is identical everywhere;
-- only the count drops, because one boxed call allocates hundreds of megabytes
-- at n=64 and several gigabytes above it, so extra samples buy no information
-- for that path and do buy a thrashing host.
defaultSamples :: CeilArm -> Int -> (Int, Int)
defaultSamples arm n
  | n <= 64 = (12, 3)
  | n <= 128 = (5, 1)
  | n <= 256 = (3, 1)
  | isBoxed arm = (1, 0)
  | otherwise = (3, 1)

-- | The arms that run through 'F.Array' and therefore box every 'Double'.
isBoxed :: CeilArm -> Bool
isBoxed CeilSquare = True
isBoxed CeilNumHaskArray = True
isBoxed CeilMatMulD = True
isBoxed _ = False

-- | A strict scalar triple loop accumulating in 'Double'. This is the
-- definitional oracle for the whole study and is also an arm in its own right.
loopKernel :: forall n. (KnownNat n) => Input n -> Square n Double
loopKernel (Input a b) = F.unsafeTabulate $ \case
  [i, j] -> go 0 0
    where
      go !k !acc
        | k >= dim = acc
        | otherwise = go (k + 1) (acc + F.unsafeIndex a [i, k] * F.unsafeIndex b [k, j])
  _ -> error "matmul witness: expected a rank-two index"
  where
    dim = fromIntegral (natVal (Proxy @n))
{-# NOINLINE loopKernel #-}

-- | Forward pass only: 'matMulD' with the pullback never invoked.
matMulDKernel :: forall n. (KnownNat n) => Input n -> Square n Double
matMulDKernel (Input a b) = fst (runDiff matMulD (a, b))
{-# NOINLINE matMulDKernel #-}

-- | @8 * Y@ is an integer matrix for this input generation: A has denominator
-- 4 and B denominator 2.
aN :: Int -> Int -> Integer
aN i j = fromIntegral ((i + 2 * j) `mod` 7 - 3)

bN :: Int -> Int -> Integer
bN i j = fromIntegral ((2 * i + j) `mod` 5 - 2)

-- | @sum (8 * Y)@ computed exactly from column and row sums: no matrix
-- multiplication, no floating point.
exactChecksum8 :: Int -> Integer
exactChecksum8 n = sum [sum [aN i k | i <- [0 .. n - 1]] * sum [bN k j | j <- [0 .. n - 1]] | k <- [0 .. n - 1]]

-- | @sum (8 * Y)@ read off a materialised result. Every term and every partial
-- sum is an exactly representable integer, so the comparison against
-- 'exactChecksum8' is exact and order-independent.
checksum8 :: [Double] -> Double
checksum8 = foldl' (\s y -> s + 8 * y) 0

flat :: Square n Double -> [Double]
flat = toList

maxAbsDiff :: [Double] -> [Double] -> Double
maxAbsDiff xs ys = foldl' (\m (x, y) -> max m (abs (x - y))) 0 (zip xs ys)

medianOf :: [Double] -> Double
medianOf xs = case exactQuantiles [0.5] xs of
  Just (q : _) -> q
  _ -> 0 / 0

nanoTimes :: [(Nanos, Bytes)] -> [Double]
nanoTimes = map (fromIntegral . unNanos . fst)

-- | The same naive @i j k@ loop as 'loopKernel', over contiguous unboxed
-- 'Double' buffers: no blocking, no loop reordering, no SIMD intrinsic. This is
-- the control that separates GHC boxing and boxed-array allocation from the
-- arithmetic and the index order.
unboxedKernel :: Int -> Ptr Double -> Ptr Double -> Ptr Double -> IO ()
unboxedKernel n pa pb pc = rows 0
  where
    rows i
      | i >= n = pure ()
      | otherwise = cols i 0 >> rows (i + 1)
    cols i j
      | j >= n = pure ()
      | otherwise = do
          acc <- dotk i j 0 0
          pokeElemOff pc (i * n + j) acc
          cols i (j + 1)
    dotk i j k !acc
      | k >= n = pure acc
      | otherwise = do
          x <- peekElemOff pa (i * n + k)
          y <- peekElemOff pb (k * n + j)
          dotk i j (k + 1) (acc + x * y)

-- | The same naive accumulation as 'unboxedKernel' with the loop order changed
-- from @i j k@ to @i k j@: the inner loop now walks @b@ and @c@ along rows, so
-- every access in the innermost loop is contiguous. Loop order is the only
-- difference from 'unboxedKernel'; the multiply count, the arithmetic, the
-- buffers and the absence of blocking, reordering and SIMD intrinsics are
-- identical. It isolates the cost of stride-@n@ access to @b@.
unboxedKernelKj :: Int -> Ptr Double -> Ptr Double -> Ptr Double -> IO ()
unboxedKernelKj n pa pb pc = zero 0 >> rows 0
  where
    -- beta=0: the accumulator must start empty on every call
    zero t
      | t >= n * n = pure ()
      | otherwise = pokeElemOff pc t 0 >> zero (t + 1)
    rows i
      | i >= n = pure ()
      | otherwise = kloop i 0 >> rows (i + 1)
    kloop i k
      | k >= n = pure ()
      | otherwise = do
          x <- peekElemOff pa (i * n + k)
          inner i k x 0
          kloop i (k + 1)
    inner i k x j
      | j >= n = pure ()
      | otherwise = do
          acc <- peekElemOff pc (i * n + j)
          y <- peekElemOff pb (k * n + j)
          pokeElemOff pc (i * n + j) (acc + x * y)
          inner i k x (j + 1)

-- | Longest decimal-free summary row, printed after every arm so a truncated
-- capture still reads.
type SummaryRow = (Int, String, Double, Double)

recordRow :: IORef [SummaryRow] -> Int -> String -> [(Nanos, Bytes)] -> IO ()
recordRow ref n name samples = do
  let times = nanoTimes samples
      gflopsOf ns = 2 * fromIntegral n * fromIntegral n * fromIntegral n / ns
  modifyIORef' ref ((n, name, gflopsOf (minimum times), gflopsOf (medianOf times)) :)
  putStrLn $
    printf
      "gflops n=%d arm=%s min=%.4f median=%.4f"
      n
      name
      (gflopsOf (minimum times) :: Double)
      (gflopsOf (medianOf times) :: Double)

printSummary :: IORef [SummaryRow] -> IO ()
printSummary ref = do
  rows <- readIORef ref
  putStrLn "\n# summary (n, arm, min_gflops, median_gflops)"
  forM_ (reverse rows) $ \(n, name, mn, md) ->
    putStrLn $ printf "summary n=%d arm=%s min_gflops=%.4f median_gflops=%.4f" n (name :: String) (mn :: Double) (md :: Double)

-- | Measure one pure arm: the timed action evaluates the kernel and forces
-- every output element, nothing else.
measurePure ::
  forall n.
  (KnownNat n, KnownNats '[n, n]) =>
  IORef [SummaryRow] ->
  Input n ->
  [Double] ->
  Integer ->
  CeilArm ->
  (Input n -> Square n Double) ->
  IO ()
measurePure ref input expected expectedCheck arm kernel = do
  let n = fromIntegral (natVal (Proxy @n))
  (nRuns, nWarmups) <- samplesFor arm n
  let -- One shared thunk per sample: the kernel runs once, its result is forced
      -- elementwise, and the same forced value is the emitted payload. Calling
      -- the kernel twice would time two multiplications per sample.
      action i = let r = kernel i in evaluate (forceArray r) >> pure r
  warmupClock clockWarmups
  warmupPayload nWarmups (evaluate . forceArray . kernel) input
  measured <- nShot nRuns (timeSpaceIO action) input
  case measured of
    Nothing -> putStrLn "FAIL: no samples" >> exitFailure
    Just (samples, actual) -> do
      let actualFlat = flat actual
          times = nanoTimes samples
      putStrLn $ printf "\narm=%s n=%d flops=%d runs=%d warmups=%d" (ceilArmName arm) n (2 * n * n * n :: Int) nRuns nWarmups
      putStrLn $ printf "min_ns=%d median_ns=%d" (round (minimum times) :: Int) (round (medianOf times) :: Int)
      putStrLn $ "raw_ns=" <> show (map (round :: Double -> Int) times)
      putStrLn $ "raw_bytes=" <> show (map (unBytes . snd) samples)
      putStrLn $
        printf
          "checksum8=%.1f independent8=%.1f elementwise_exact=%s checksum_exact=%s"
          (checksum8 actualFlat)
          (fromIntegral expectedCheck :: Double)
          (show (actualFlat == expected) :: String)
          (show (checksum8 actualFlat == (fromIntegral expectedCheck :: Double)) :: String)
      unless (actualFlat == expected && checksum8 actualFlat == fromIntegral expectedCheck) $ do
        putStrLn "FAIL: element or checksum mismatch"
        exitFailure
      recordRow ref n (ceilArmName arm) samples

-- ---------------------------------------------------------------------------
-- Accelerate / vecLib
-- ---------------------------------------------------------------------------

foreign import ccall unsafe "cblas_dgemm"
  cblasDgemm ::
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CDouble ->
    Ptr CDouble ->
    CInt ->
    Ptr CDouble ->
    CInt ->
    CDouble ->
    Ptr CDouble ->
    CInt ->
    IO ()

foreign import ccall unsafe "cblas_sgemm"
  cblasSgemm ::
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CInt ->
    CFloat ->
    Ptr CFloat ->
    CInt ->
    Ptr CFloat ->
    CInt ->
    CFloat ->
    Ptr CFloat ->
    CInt ->
    IO ()

cblasRowMajor :: CInt
cblasRowMajor = 101

cblasNoTrans :: CInt
cblasNoTrans = 111

-- | Accelerate's SPMD workers are real threads in the calling process, so the
-- thread count libproc reports is the count BLAS actually used. This is
-- evidence, not configuration: nothing here sets a thread count.
foreign import ccall unsafe "getpid"
  cGetPid :: IO CInt

-- @int proc_pidinfo(int pid, int flavor, uint64_t arg, void *buffer, int size)@
foreign import ccall unsafe "proc_pidinfo"
  cProcPidinfo :: CInt -> CInt -> CULLong -> Ptr () -> CInt -> IO CInt

-- PROC_PIDLISTTHREADS
procPidListThreads :: CInt
procPidListThreads = 6

threadCount :: IO Int
threadCount = do
  pid <- cGetPid
  fp <- mallocForeignPtrBytes bufBytes
  withForeignPtr fp $ \p -> do
    written <- cProcPidinfo pid procPidListThreads 0 (castPtr p) (fromIntegral bufBytes)
    pure (max 0 (fromIntegral written) `div` 8)
  where
    bufBytes = 8 * 1024 :: Int

-- | @VECLIB_MAXIMUM_THREADS@ as this process sees it, so a capture says which
-- regime produced it.
veclibThreadsEnv :: IO String
veclibThreadsEnv = fromMaybe "unset" <$> lookupEnv "VECLIB_MAXIMUM_THREADS"

-- | One @cblas_dgemm@ or @cblas_sgemm@ call into a preallocated row-major
-- output buffer. The timed action is the library call alone: it writes memory,
-- so there is nothing left to force.
measureBlas ::
  IORef [SummaryRow] ->
  Int ->
  [Double] ->
  [Double] ->
  [Double] ->
  Integer ->
  CeilArm ->
  IO ()
measureBlas ref n inputA inputB expected expectedCheck arm = do
  (nRuns, nWarmups) <- samplesFor arm n
  threadsBefore <- threadCount
  measured <- case arm of
    CeilDgemm -> withDoubles inputA inputB $ \a b c -> runBlas nRuns nWarmups (dgemmCall n a b c) (dgemmRead n c)
    _ -> withFloats inputA inputB $ \a b c -> runBlas nRuns nWarmups (sgemmCall n a b c) (sgemmRead n c)
  threadsAfter <- threadCount
  case measured of
    Nothing -> putStrLn "FAIL: no samples" >> exitFailure
    Just (samples, actual) -> do
      let times = nanoTimes samples
          worst = maxAbsDiff actual expected
          checkGap = abs (checksum8 actual - fromIntegral expectedCheck :: Double)
      putStrLn $ printf "\narm=%s n=%d flops=%d runs=%d warmups=%d" (ceilArmName arm) n (2 * n * n * n :: Int) nRuns nWarmups
      putStrLn $ printf "process_threads_before=%d process_threads_after=%d" (threadsBefore :: Int) (threadsAfter :: Int)
      putStrLn $ printf "min_ns=%d median_ns=%d" (round (minimum times) :: Int) (round (medianOf times) :: Int)
      putStrLn $ "raw_ns=" <> show (map (round :: Double -> Int) times)
      putStrLn $ "raw_bytes=" <> show (map (unBytes . snd) samples)
      putStrLn $
        printf
          "checksum8=%.6f independent8=%.1f elementwise_exact=%s max_abs_diff=%.3e"
          (checksum8 actual)
          (fromIntegral expectedCheck :: Double)
          (show (actual == expected) :: String)
          worst
      unless (checkGap <= 1e-6 && worst <= 1e-9) $ do
        putStrLn "FAIL: element or checksum mismatch"
        exitFailure
      recordRow ref n (ceilArmName arm) samples

-- | Measure an unboxed control: fill contiguous buffers once, then time the
-- loop plus a single read of the last output element, which is what forces the
-- write-through to have happened.
measureUnboxed ::
  IORef [SummaryRow] ->
  Int ->
  String ->
  (Int -> Ptr Double -> Ptr Double -> Ptr Double -> IO ()) ->
  [Double] ->
  [Double] ->
  [Double] ->
  Integer ->
  IO ()
measureUnboxed ref n label kernel inputA inputB expected expectedCheck = do
  (nRuns, nWarmups) <- samplesFor CeilUnboxed n
  a <- mallocForeignPtrArray (n * n)
  b <- mallocForeignPtrArray (n * n)
  c <- mallocForeignPtrArray (n * n)
  withForeignPtr a $ \pa -> pokeArray pa inputA
  withForeignPtr b $ \pb -> pokeArray pb inputB
  let call =
        withForeignPtr a $ \pa ->
          withForeignPtr b $ \pb ->
            withForeignPtr c $ \pc -> kernel n pa pb pc
      action = do
        call
        withForeignPtr c $ \pc -> peekElemOff pc (n * n - 1) >>= evaluate
  warmupClock clockWarmups
  warmupPayload nWarmups (const action) ()
  measured <- nShot nRuns (timeSpaceIO (\_ -> void action)) ()
  actual <- withForeignPtr c (peekArray (n * n))
  case measured of
    Nothing -> putStrLn "FAIL: no samples" >> exitFailure
    Just (samples, ()) -> do
      let times = nanoTimes samples
      putStrLn $ printf "\narm=%s n=%d flops=%d runs=%d warmups=%d" label n (2 * n * n * n :: Int) nRuns nWarmups
      putStrLn $ printf "min_ns=%d median_ns=%d" (round (minimum times) :: Int) (round (medianOf times) :: Int)
      putStrLn $ "raw_ns=" <> show (map (round :: Double -> Int) times)
      putStrLn $ "raw_bytes=" <> show (map (unBytes . snd) samples)
      putStrLn $
        printf
          "checksum8=%.1f independent8=%.1f elementwise_exact=%s max_abs_diff=%.3e"
          (checksum8 actual)
          (fromIntegral expectedCheck :: Double)
          (show (actual == expected) :: String)
          (maxAbsDiff actual expected)
      unless (actual == expected && checksum8 actual == fromIntegral expectedCheck) $ do
        putStrLn "FAIL: element or checksum mismatch"
        exitFailure
      recordRow ref n label samples

-- | Allocate, fill, warm, and sample one BLAS arm. Inputs are the same
-- pre-forced arrays the pure arms consume, flattened in row-major order.
runBlas :: Int -> Int -> (() -> IO ()) -> IO [Double] -> IO (Maybe ([(Nanos, Bytes)], [Double]))
runBlas nRuns nWarmups call readOut = do
  warmupClock clockWarmups
  warmupPayload nWarmups (\_ -> call ()) ()
  measured <- nShot nRuns (timeSpaceIO (\_ -> void (call ()))) ()
  actual <- readOut
  pure (fmap (\(samples, ()) -> (samples, actual)) measured)

withDoubles :: [Double] -> [Double] -> (ForeignPtr CDouble -> ForeignPtr CDouble -> ForeignPtr CDouble -> IO a) -> IO a
withDoubles as bs k = do
  a <- mallocForeignPtrArray (length as)
  b <- mallocForeignPtrArray (length bs)
  c <- mallocForeignPtrArray (length as)
  withForeignPtr a $ \pa ->
    withForeignPtr b $ \pb -> do
      pokeArray pa (map realToFrac as)
      pokeArray pb (map realToFrac bs)
      k a b c

withFloats :: [Double] -> [Double] -> (ForeignPtr CFloat -> ForeignPtr CFloat -> ForeignPtr CFloat -> IO a) -> IO a
withFloats as bs k = do
  a <- mallocForeignPtrArray (length as)
  b <- mallocForeignPtrArray (length bs)
  c <- mallocForeignPtrArray (length as)
  withForeignPtr a $ \pa ->
    withForeignPtr b $ \pb -> do
      pokeArray pa (map realToFrac as :: [CFloat])
      pokeArray pb (map realToFrac bs :: [CFloat])
      k a b c

dgemmCall :: Int -> ForeignPtr CDouble -> ForeignPtr CDouble -> ForeignPtr CDouble -> () -> IO ()
dgemmCall n a b c _ =
  withForeignPtr a $ \pa ->
    withForeignPtr b $ \pb ->
      withForeignPtr c $ \pc ->
        cblasDgemm cblasRowMajor cblasNoTrans cblasNoTrans nn nn nn 1 pa nn pb nn 0 pc nn
  where
    nn = fromIntegral n

sgemmCall :: Int -> ForeignPtr CFloat -> ForeignPtr CFloat -> ForeignPtr CFloat -> () -> IO ()
sgemmCall n a b c _ =
  withForeignPtr a $ \pa ->
    withForeignPtr b $ \pb ->
      withForeignPtr c $ \pc ->
        cblasSgemm cblasRowMajor cblasNoTrans cblasNoTrans nn nn nn 1 pa nn pb nn 0 pc nn
  where
    nn = fromIntegral n

dgemmRead :: Int -> ForeignPtr CDouble -> IO [Double]
dgemmRead n c = withForeignPtr c (fmap (map realToFrac) . peekArray (n * n))

-- | Elementwise reference for sizes where the boxed naive loop is too
-- expensive to materialise: one Accelerate @cblas_dgemm@ call. This input
-- generation makes that legitimate — every product is a multiple of 1/8 and
-- every partial sum stays below 2^53 in magnitude, so the double arithmetic is
-- exact and independent of summation order. 'exactChecksum8' still gates it
-- against an integer computation that involves no matrix multiplication.
anchorAt :: Int -> [Double] -> [Double] -> IO [Double]
anchorAt n inputA inputB =
  withDoubles inputA inputB $ \a b c -> do
    dgemmCall n a b c ()
    dgemmRead n c

sgemmRead :: Int -> ForeignPtr CFloat -> IO [Double]
sgemmRead n c = withForeignPtr c (fmap (map realToFrac) . peekArray (n * n))

-- ---------------------------------------------------------------------------
-- driver
-- ---------------------------------------------------------------------------

ceilingSizes :: [Int]
ceilingSizes = [8, 16, 32, 64, 128, 256, 512]

main :: IO ()
main = do
  hSetBuffering stdout LineBuffering
  enabled <- getRTSStatsEnabled
  unless enabled $ do
    putStrLn "allocation statistics disabled; rerun: cabal run circuits-mat-matmul -- +RTS -T -RTS"
    exitFailure
  args <- getArgs
  let (mode, rest) = case args of
        (m : more) -> (m, more)
        [] -> ("", [])
      sizes = case rest of
        (s : _) -> map read (splitOn ',' s)
        [] -> ceilingSizes
  case rest of
    (_ : r : _) -> writeIORef runsOverride (read r)
    _ -> pure ()
  case rest of
    (_ : _ : a : _) -> writeIORef armOverride (Just a)
    _ -> pure ()
  chosen <- readIORef armOverride
  let pool = case mode of
        "--blas" -> blasArms
        "--controls" -> controlsArms
        _ -> ceilArms
      arms = case chosen of
        Nothing -> pool
        Just name -> filter ((== name) . ceilArmName) pool
  case mode of
    "" -> pairMain
    _ | null arms -> putStrLn ("unknown arm: " <> fromMaybe "" chosen) >> exitFailure
    "--ceiling" -> ceilingMain sizes arms
    "--blas" -> ceilingMain sizes arms
    "--controls" -> ceilingMain sizes arms
    _ -> do
      putStrLn "usage: circuits-mat-matmul [--ceiling|--blas|--controls] [n,n,...] [runs] [arm]"
      exitFailure

splitOn :: Char -> String -> [String]
splitOn c s = case break (== c) s of
  (x, []) -> [x]
  (x, _ : rest) -> x : splitOn c rest

ceilingMain :: [Int] -> [CeilArm] -> IO ()
ceilingMain sizes arms = do
  caps <- getNumCapabilities
  vlib <- veclibThreadsEnv
  threads <- threadCount
  putStrLn "circuits-mat matmul ceiling"
  putStrLn $ "compiler=" <> show compilerVersion <> "; rts_capabilities=" <> show caps
  putStrLn $ "VECLIB_MAXIMUM_THREADS=" <> vlib <> "; process_threads_at_start=" <> show threads
  putStrLn "generation: A(i,j)=((i+2j) mod 7 - 3)/4; B(i,j)=((2i+j) mod 5 - 2)/2"
  putStrLn "timed action: pure arms evaluate the kernel and force every output Double; BLAS arms are the cblas call alone, which writes its output buffer"
  putStrLn "oracle: strict scalar triple loop (the direct-loop arm), plus an exact integer checksum sum(8Y) from column/row sums with no matrix multiplication"
  putStrLn "timing is continuous and allocation is the raw RTS delta without forced GC; both include runner work inside each interval"
  putStrLn $ "arms=" <> intercalate "," (map ceilArmName arms)
  ref <- newIORef []
  when (8 `elem` sizes) $ ceilAt (Proxy @8) ref arms
  when (16 `elem` sizes) $ ceilAt (Proxy @16) ref arms
  when (32 `elem` sizes) $ ceilAt (Proxy @32) ref arms
  when (64 `elem` sizes) $ ceilAt (Proxy @64) ref arms
  when (128 `elem` sizes) $ ceilAt (Proxy @128) ref arms
  when (256 `elem` sizes) $ ceilAt (Proxy @256) ref arms
  when (512 `elem` sizes) $ ceilAt (Proxy @512) ref arms
  printSummary ref

-- | One size: build and force the input, materialise the definitional oracle,
-- cross-check it against the list-comprehension reference at small n, check the
-- exact integer checksum, then run every requested arm.
ceilAt ::
  forall n.
  (KnownNat n, KnownNats '[n, n]) =>
  Proxy n ->
  IORef [SummaryRow] ->
  [CeilArm] ->
  IO ()
ceilAt _ ref arms = do
  let input = inputN @n
      n = fromIntegral (natVal (Proxy @n))
      expectedCheck = exactChecksum8 n
      (inputA, inputB) = case input of Input a b -> (flat a, flat b)
  _ <- evaluate (forceInput input)
  (expected, oracleName) <-
    if n <= 128
      then do
        loopOut <- evaluate (forceArray (loopKernel input)) >> pure (loopKernel input)
        let xs = flat loopOut
        when (n <= 64) $
          unless (flat (reference input) == xs) $ do
            putStrLn "FAIL: direct-loop kernel disagrees with the list-comprehension reference"
            exitFailure
        pure (xs, "direct-loop")
      else do
        -- The boxed naive oracle allocates ~1.4 kB of garbage per multiply-add,
        -- which is 23 GB at n=256 and 188 GB at n=512: on this 8 GB host it
        -- stalls the capture before the BLAS arm is reached. Above n=128 the
        -- anchor is one dgemm call instead. That is legitimate only because
        -- this input generation makes every product a multiple of 1/8 and every
        -- partial sum exactly representable, so dgemm's result is order
        -- independent; 'exactChecksum8' still gates the anchor against an
        -- integer computation that involves no matrix multiplication.
        xs <- anchorAt n inputA inputB
        pure (xs, "accelerate-dgemm")
  unless (checksum8 expected == fromIntegral expectedCheck) $ do
    putStrLn $ "FAIL: " <> oracleName <> " checksum8=" <> show (checksum8 expected) <> " independent8=" <> show expectedCheck
    exitFailure
  putStrLn $ printf "\n@ n=%d elements=%d flops=%d oracle=%s oracle_checksum8=%.1f" n (n * n :: Int) (2 * n * n * n :: Int) (oracleName :: String) (fromIntegral expectedCheck :: Double)
  forM_ arms $ \arm ->
    case arm of
      CeilLoop -> measurePure ref input expected expectedCheck arm loopKernel
      CeilSquare -> measurePure ref input expected expectedCheck arm squareKernel
      CeilNumHaskArray -> measurePure ref input expected expectedCheck arm directKernel
      CeilMatMulD -> measurePure ref input expected expectedCheck arm matMulDKernel
      CeilUnboxed -> measureUnboxed ref n "unboxed-loop" unboxedKernel inputA inputB expected expectedCheck
      CeilUnboxedKj -> measureUnboxed ref n "unboxed-ikj" unboxedKernelKj inputA inputB expected expectedCheck
      CeilDgemm -> measureBlas ref n inputA inputB expected expectedCheck arm
      CeilSgemm -> measureBlas ref n inputA inputB expected expectedCheck arm
