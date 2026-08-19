-- | Baseline measurement helpers for circuits-mat.
module Circuit.Mat.Machina.Baseline
  ( -- * Measurement
    measure,
    measureN,
  )
where

import Circuit.Meter.Time (tick, ticksN)
import Control.DeepSeq (NFData)

-- | Measure a single function call once.
measure :: (NFData b) => String -> (a -> b) -> a -> IO ()
measure label f x = do
  (t, _) <- tick f x
  putStrLn $ "  " ++ label ++ ": " ++ show t ++ " ns"

-- | Measure a function over @n@ iterations, reporting the median or mean.
measureN :: (NFData b) => Int -> String -> (a -> b) -> a -> IO ()
measureN n label f x = do
  (t, _) <- ticksN n f x
  putStrLn $ "  " ++ label ++ ": " ++ show t ++ " ns/iter"
