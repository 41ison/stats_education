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

## Como executar

Requer **R (4.1 ou superior)** e os pacotes abaixo:

```r
install.packages(c("shiny", "bslib", "plotly", "datasauRus"))
```

A partir da pasta do projeto, execute o aplicativo desejado:

```r
shiny::runApp("app01.R")
shiny::runApp("app02.R")
```

No **Positron** ou no **RStudio**, também é possível abrir o arquivo `.R` correspondente e clicar no botão de execução do Shiny (*Run App*).

## Licença

Distribuído sob a licença MIT. Veja o arquivo [LICENSE](LICENSE).
