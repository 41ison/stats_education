# Educação em Estatística com R/Shiny

Coleção de aplicativos interativos em R/Shiny, em português, para o ensino prático de estatística e visualização de dados.

## Aplicativos

### `app01.R` — Sinal ou ruído? Significância estatística em múltiplos testes

Demonstra por que o **p-valor ajustado (FDR)** deve substituir o p-valor nominal quando milhares de hipóteses são testadas simultaneamente (como em proteômica e transcriptômica).

- **Experiência interativa:** *volcano plot* animado que alterna entre p-valores nominais e ajustados por Benjamini-Hochberg, revelando quantos candidatos iniciais eram apenas ruído.
- **Simulação configurável:** controle do total de proteínas, percentual de efeitos reais e número de réplicas por grupo, com comparação entre os critérios nominal, FDR e Bonferroni.
- **Guia conceitual:** aba dedicada à anatomia do *volcano plot*, escalas `log2(FC)` e `-log10(p)` e história da expressão "estatisticamente significativo".

### `app02.R` — Mesmos números, histórias opostas: por que visualizar os dados

Mostra por que tabelas de resumo (média, desvio-padrão, correlação e regressão linear) nunca substituem a inspeção visual dos dados, usando o **Quarteto de Anscombe** e o **Datasaurus Dozen**.

- **Experiência interativa:** interruptor que parte de resumos gráficos idênticos (centroide ± 1 DP e reta de regressão) para revelar os pontos brutos e animar a transição entre diferentes formas com as mesmas estatísticas.
- **Comparação panorâmica:** painel lado a lado de todos os subconjuntos da coleção selecionada e tabela contrastando métricas clássicas (*r* de Pearson, *R*²) e robustas (mediana/IQR, ρ de Spearman).
- **Armadilhas e boas práticas:** demonstração interativa do que gráficos de barras (*dynamite plots*) escondem em variáveis contínuas e recomendações de alternativas visuais.

### `app03.R` — Regressão linear em proteômica com `limma`: Empirical Bayes e OLS vs. M-Huber

Explica passo a passo como funciona a modelagem linear por proteína do pacote **`limma`** nas configurações padrão, a moderação de variâncias por **Empirical Bayes (`eBayes`)**, a leitura de `topTable()` e a diferença prática entre **mínimos quadrados ordinários (`method = "ls"`)** e o **estimador robusto M de Huber (`method = "robust"`)**.

- **Proteoma e Empirical Bayes:** comparação interativa das 4 combinações (`OLS`/`M-Huber` × `t comum`/`eBayes`), *volcano plot* clicável e visualização direta do *shrinkage* das variâncias individuais $s_g^2 \to \tilde{s}_g^2$ rumo ao prior global $s_0^2$ com ganho de $d_0$ graus de liberdade.
- **Laboratório OLS vs. M-Huber por proteína:** ajuste simultâneo das duas retas sobre a proteína selecionada (com controle para perturbar manualmente uma réplica) ao lado das curvas de peso $w(u)$, perda $\rho(u)$ e influência $\psi(u)$ de Huber ($k = 1{,}345$).
- **Estrutura do `limma` e interpretação:** demonstração ao vivo da matriz de delineamento `design`, código R equivalente, equações do `eBayes` e anatomia completa das colunas de `topTable()` (`logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val` e `B`).

## Como executar

Requer **R (4.1 ou superior)** e os pacotes abaixo:

```r
install.packages(c("shiny", "bslib", "plotly", "datasauRus"))
```

A partir da pasta do projeto, execute o aplicativo desejado:

```r
shiny::runApp("app01.R")
shiny::runApp("app02.R")
shiny::runApp("app03.R")
```

No **Positron** ou no **RStudio**, também é possível abrir o arquivo `.R` correspondente e clicar no botão de execução do Shiny (*Run App*).

## Licença

Distribuído sob a licença MIT. Veja o arquivo [LICENSE](LICENSE).
