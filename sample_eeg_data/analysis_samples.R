# 読み込み -----
#  -------

eeg <- read.csv("C:/Users/zhang/OneDrive/Desktop/R_study/sample_eeg_data/eeg_thi_repeated_sample.csv")
head(eeg)

# A,B,Cを文字からカテゴリに変更
# 他は数字なのでOK
eeg$region <- factor(eeg$region, 
                     levels = c("A","B","C"))

# グラフ、散布図 -----

library(ggplot2)

#  同じ被験者のA・B・Cを線で結ぶ
ggplot(eeg, aes(x=region,y=power,group=subject_id)) +
  geom_line(alpha=0.4)+
  geom_point(alpha=0.6)+
  labs(x="領域",y="EEGパワー")+
  theme_minimal()

#  THIとEEGパワーの散布図と回帰直線を領域ごとに表示

ggplot(eeg, aes(x=thi, y=power))+
  geom_point(alpha = 0.7)+
  geom_smooth(method = "lm",formula = y~x,se=FALSE)+
  facet_wrap(~region)+
  labs(x = "THIスコア", y = "EEGパワー") +
  theme_minimal()

# 個人差だけのモデル m1 -----

library(lme4)

# 1             → 全員に共通するパワーの基準値
# 1 | subject_id → その基準値からのズレを、被験者ごとに持たせる

m0 <- lmer(power ~ 1+(1|subject_id),
           data = eeg,REML=TRUE)

# 個人差指標を固定効果から求める

# 分散の推定結果の表
variance_table <- as.data.frame(VarCorr(m0))

v_subject  <- variance_table$vcov[variance_table$grp == "subject_id"]
v_residual <- variance_table$vcov[variance_table$grp == "Residual"]

# 固定効果の分散は全員共通の0
# m0は説明変数なしで、切片のみなので
v_fixed <- 0

# 3種類の分散の合計
v_total <- v_fixed + v_subject + v_residual

# 各指標の計算
icc_m0 <- v_subject / (v_subject+v_residual)
r2_marginal_m0 <- v_fixed / v_total
r2_conditional_m0 <- (v_fixed+v_subject) / v_total


# パーセントにして表示
round(100 * c(
  ICC = icc_m0,
  R2_marginal = r2_marginal_m0,
  R2_conditional = r2_conditional_m0
), 1)


# 領域とTHIを加えたモデル ----

# THIを平均点を基準にして、10点単位にする
# 例：平均より10点高い人は 1、10点低い人は -1
eeg$thi10 <- (eeg$thi - mean(eeg$thi)) / 10

# 領域差とTHIとの関連を加える
# (1 | subject_id) は、前と同じく被験者ごとの基準値のズレ
m1 <- lme4::lmer(
  power ~ region + thi10 + (1|subject_id),
  data = eeg,
  REML = TRUE
)

# 固定効果の推定値を表示する
lme4::fixef(m1)


# THIの傾きが領域で違うモデル m2 ----
m2 <- lme4::lmer(
  power ~ region * thi10 + (1 | subject_id),
  data = eeg,
  REML = TRUE
)

# 固定効果の推定値を表示
b <- lme4::fixef(m2)
b

# モデル比較 ----

# REMLは自由度が異なるため比較できない
# よって、MLに変更

# m0,m1,m2の順に比べる
# REML = FALSE でMLに切り替えて、比較用のモデルを作る
m0_ml <- update(m0, REML = FALSE)
m1_ml <- update(m1, REML = FALSE)
m2_ml <- update(m2, REML = FALSE)

# 比較表を出す。各行の検定結果は、直前のモデルとの比較
anova(m0_ml, m1_ml, m2_ml)


# 採用モデルの確認　m2の分散と指標 ----

# 各行について、領域とTHIだけで予測する
# re.form = NA で、被験者ごとのランダム切片を予測に含めない
pred_fixed <- predict(m2, re.form = NA)
v_fixed <- var(pred_fixed)

# 残る2つの分散は、前回の m0 と同じように表から取り出す
variance_m2 <- as.data.frame(lme4::VarCorr(m2))
v_subject  <- variance_m2$vcov[variance_m2$grp == "subject_id"]
v_residual <- variance_m2$vcov[variance_m2$grp == "Residual"]

v_total <- v_fixed + v_subject + v_residual

# まず、分散そのものを表示
round(c(Fixed = v_fixed, Subject = v_subject, Residual = v_residual), 3)

# 次に、分散を割合にして表示
round(100 * c(
  ICC_adjusted = v_subject / (v_subject + v_residual),
  R2_marginal = v_fixed / v_total,
  R2_conditional = (v_fixed + v_subject) / v_total
), 1)


# ある被験者の領域ごとの回帰式を出してみる

id <- "S01"

# 固定効果の係数を取り出す
b <- lme4::fixef(m2)

# その被験者のランダム切片を取り出す
subject_intercepts <- 
  lme4::ranef(m2)$subject_id
b_subject <- subject_intercepts[id, "(Intercept)"]

# 領域ごとの切片に、同じ被験者のランダム切片を足す
# "(Intercept)"で基準のAの切片を出せる
intercept <- c(
  A = b[["(Intercept)"]],
  B = b[["(Intercept)"]] + b[["regionB"]],
  C = b[["(Intercept)"]] + b[["regionC"]]
) + b_subject


# 領域ごとの傾き。Aを基準に、BとCはそれぞれの傾きの差を足す
slope <- c(
  A = b[["thi10"]],
  B = b[["thi10"]] + b[["regionB:thi10"]],
  C = b[["thi10"]] + b[["regionC:thi10"]]
)

# 数値を「切片 + 傾き × thi10」の形で表示
data.frame(
  subject_id = id,
  region = names(intercept),
  equation = sprintf("power_hat = %.4f %+.4f * thi10", intercept, slope)
)
# 数値を「切片 + 傾き × thi10」の形で表示
data.frame(
  subject_id = id,
  region = names(intercept),
  equation = sprintf("power_hat = %.4f %+.4f * thi10", intercept, slope)
)


# モデルの残差を確認 ----

predicted <- fitted(m2)

error <- residuals(m2)

# 予測パワーの大きさで、残差の変化あるか
plot(
  predicted,error,
  xlab = "予測パワー",
  ylab = "残差",
  main="予測値と残差"
)
abline(h=0, col="red",lty=2)

# 残差の分布が正規分布から外れてないか
qqnorm(error, main="残差のQ-Qプロット")
qqline(error,col="red")


# 領域ごとのTHIの傾きと95%信頼区間 ----

# thi10 が1増えるとき（THIが10点高い人を比べるとき）の
# 予測パワーの差を、A・B・Cそれぞれについて求める
slopes <- emmeans::emtrends(m2, specs = ~ region, var = "thi10")
confint(slopes)

# 領域間で傾きを比較し、3組の比較をTukey法で調整する
slope_differences <- pairs(slopes, adjust = "tukey")
confint(slope_differences)
