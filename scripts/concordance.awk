# input: CHROM \t SAMPLE=GT:DP \t ...   ;  variable T = minimum DP in all three samples
{
  for (i = 2; i <= NF; i++) {
    split($i, a, "="); name = a[1]; split(a[2], b, ":"); gt[name] = b[1]; dp[name] = b[2]
  }
  kid = "SRR27997292"; dad = "SRR27997290"; mom = "SRR27997291"
  if (gt[kid] ~ /\./ || gt[dad] ~ /\./ || gt[mom] ~ /\./) next
  if (dp[kid] < T || dp[dad] < T || dp[mom] < T) next
  split(gt[kid], k, /[\/|]/); split(gt[dad], f, /[\/|]/); split(gt[mom], m, /[\/|]/)
  n++
  ok = ((k[1]==f[1]||k[1]==f[2]) && (k[2]==m[1]||k[2]==m[2])) || ((k[2]==f[1]||k[2]==f[2]) && (k[1]==m[1]||k[1]==m[2]))
  if (ok) c++
}
END { printf "DP>=%d sites=%d consistent=%d violations=%d concordance=%.2f%%\n", T, n, c, n-c, 100*c/n }
