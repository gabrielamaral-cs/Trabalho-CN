# Calibração de um Sensor de Temperatura para IoT

Projeto desenvolvido para a disciplina de Cálculo Numérico do curso de Ciência da Computação da Universidade Federal de Uberlândia (UFU).

## Sobre o projeto

O projeto consiste na calibração de um sensor de temperatura NTC Vishay NTCLE100E3103, utilizando métodos numéricos para avaliar diferentes modelos matemáticos e identificar uma solução adequada para aplicações em IoT.

- **Consultoria:** Bit & Kelvin Engenharia de Sensores
- **Cliente:** AgroSense IoT Ltda.

## Métodos utilizados

- Método dos Mínimos Quadrados (MMQ);
- Método dos Mínimos Quadrados Ponderados;
- Modelo Beta;
- Modelo de Steinhart-Hart;
- Ajuste polinomial;
- Método de Newton-Raphson;
- Método da Bissecção;
- Interpolação de Newton por diferenças divididas.

## Estrutura do projeto

```text
├── dados
│   └── dados_bancada.csv
├── figuras
│   ├── aprofundamento2
│   │   ├── residuos_beta.png
│   │   ├── residuos_sh_completo.png
│   │   └── residuos_steinhart_hart.png
│   ├── tarefa1
│   │   ├── inverso_temperatura.png
│   │   └── resistencia_temperatura.png
│   ├── tarefa2
│   │   ├── erro_beta_25_85.png
│   │   └── erro_beta_34_pontos.png
│   ├── tarefa3
│   │   └── comparacao_erros.png
│   └── tarefa5
│       └── interpolacao_newton.png
├── resultados
│   └── saida_principal.txt
├── LEIAME.txt
├── README.md
├── aprofundamento1.m
├── aprofundamento2.m
├── gerar_dados_bancada.m
├── principal.m
├── tarefa1.m
├── tarefa2.m
├── tarefa3.m
├── tarefa4.m
└── tarefa5.m
```

## Implementação

| Arquivo | Descrição |
|---|---|
| `gerar_dados_bancada.m` | Geração dos dados simulados |
| `tarefa1.m` | Análise inicial dos dados |
| `tarefa2.m` | Ajuste do modelo Beta |
| `tarefa3.m` | Comparação dos modelos matemáticos |
| `tarefa4.m` | Cálculo dos alarmes do firmware |
| `tarefa5.m` | Comparação entre interpolação e MMQ |
| `aprofundamento1.m` | MMQ ponderado |
| `aprofundamento2.m` | Modelo de Steinhart-Hart completo |
| `principal.m` | Execução integrada dos scripts |
| `LEIAME.txt` | Documentação técnica e reprodutibilidade |

## Tecnologias utilizadas

- GNU Octave 11.3.0
- Qt
- Visual Studio Code
- Git e GitHub

## Como executar

Com o GNU Octave instalado, abra o terminal na pasta principal do projeto e execute:

```bash
octave --no-gui principal.m
```

Os resultados numéricos serão apresentados no terminal e os gráficos serão salvos automaticamente na pasta `figuras`.

Para gerar novamente os dados simulados, execute:

```bash
octave --no-gui gerar_dados_bancada.m
```

## Referência

- [Vishay — Datasheet NTCLE100E3](https://www.vishay.com/docs/29049/ntcle100.pdf)

Os dados utilizados neste projeto são simulados e foram gerados a partir da equação fornecida no enunciado do trabalho.