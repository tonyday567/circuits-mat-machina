-- | Baseline measurement helpers for circuits-mat.
module Circuit.Mat.Machina.Baseline
  ( -- * Measurement
    measure,
    measureN,
  )
where

import Circuit.Meter (Bracket (..), Nanos (..), clock, nShot, time)
import Control.Monad (replicateM_)
import Prelude

-- | Measure a single function call once, forcing its result to WHNF.
measure :: String -> (a -> b) -> a -> IO ()
measure label f x = do
  result <- nShot 1 (time f) x
  case result of
    Nothing -> putStrLn $ "  " ++ label ++ ": no samples"
    Just (ts, _) ->
      putStrLn $ "  " ++ label ++ ": " ++ show (unNanos (sum ts)) ++ " ns"

-- | Measure a function over @n@ iterations, reporting the arithmetic mean.
-- Non-positive counts report no samples. Later intervals are continuous and
-- include runner work between commits.
measureN :: Int -> String -> (a -> b) -> a -> IO ()
measureN n label f x = do
  replicateM_ 100 (before clock)
  result <- nShot n (time f) x
  case result of
    Nothing -> putStrLn $ "  " ++ label ++ ": no samples"
    Just (ts, _) ->
      putStrLn $ "  " ++ label ++ ": " ++ show (unNanos (sum ts `div` fromIntegral n)) ++ " ns/iter"
