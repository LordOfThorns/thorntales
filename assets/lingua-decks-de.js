/* lingua-decks-de.js
   German sample decks for Solitaire Lingua, added to LinguaDeck by lingua-game.js.
   Each deck: [category, 'ru|en', [[word, 'ru|en'], ...], 'seq'?]. "verb + preposition" makes a
   compound card (dealt as two halves). Load after lingua-game.js.
*/
(function () {
  'use strict';
  if (!window.LinguaDeck || !window.LinguaDeck.addSamples) return;

  const DECKS = {
    de_prep: {
      title: { ru: 'Немецкий: глаголы с предлогами', en: 'German: verbs with prepositions', de: 'Deutsch: Verben mit Präpositionen' },
      data: [
        ['auf', 'на, о, к|on, for', [
          ['warten + auf', 'ждать (кого-то)|wait for'], ['sich freuen + auf', 'радоваться (предстоящему)|look forward to'],
          ['achten + auf', 'обращать внимание на|pay attention to'], ['sich verlassen + auf', 'полагаться на|rely on'],
          ['sich vorbereiten + auf', 'готовиться к|prepare for'], ['antworten + auf', 'отвечать на|reply to']]],
        ['an', 'о, в, к|of, in, to', [
          ['denken + an', 'думать о|think of'], ['glauben + an', 'верить в|believe in'],
          ['sich erinnern + an', 'вспоминать о|remember'], ['teilnehmen + an', 'участвовать в|take part in'],
          ['sich gewöhnen + an', 'привыкать к|get used to'], ['zweifeln + an', 'сомневаться в|doubt']]],
        ['über', 'о, над, на|about, at', [
          ['sich freuen + über', 'радоваться (тому, что есть)|be glad about'], ['sich ärgern + über', 'злиться на|be annoyed about'],
          ['nachdenken + über', 'размышлять о|think about'], ['sich beschweren + über', 'жаловаться на|complain about'],
          ['lachen + über', 'смеяться над|laugh at'], ['diskutieren + über', 'спорить о, обсуждать|discuss']]],
        ['für', 'за, о|for', [
          ['sich interessieren + für', 'интересоваться|be interested in'], ['danken + für', 'благодарить за|thank for'],
          ['sich entscheiden + für', 'выбрать, решиться на|decide on'], ['sorgen + für', 'заботиться о|take care of'],
          ['sich entschuldigen + für', 'извиняться за|apologise for'], ['kämpfen + für', 'бороться за|fight for']]],
        ['mit', 'с|with', [
          ['anfangen + mit', 'начинать (что-то)|start with'], ['aufhören + mit', 'прекращать (что-то)|stop'],
          ['telefonieren + mit', 'говорить по телефону с|talk on the phone with'], ['sich beschäftigen + mit', 'заниматься (чем-то)|deal with'],
          ['rechnen + mit', 'рассчитывать на|count on'], ['sich treffen + mit', 'встречаться с|meet']]],
        ['von', 'о, от|of, from', [
          ['träumen + von', 'мечтать о|dream of'], ['abhängen + von', 'зависеть от|depend on'],
          ['sich erholen + von', 'оправляться от|recover from'], ['erzählen + von', 'рассказывать о|tell about'],
          ['halten + von', 'быть мнения о|think of'], ['sich verabschieden + von', 'прощаться с|say goodbye to']]],
        ['vor', 'перед, от|of, from', [
          ['Angst haben + vor', 'бояться (чего-то)|be afraid of'], ['warnen + vor', 'предостерегать от|warn of'],
          ['sich fürchten + vor', 'страшиться|fear'], ['schützen + vor', 'защищать от|protect from'],
          ['fliehen + vor', 'бежать от|flee from']]],
        ['nach', 'о, по, за|for, of', [
          ['fragen + nach', 'спрашивать о|ask about'], ['suchen + nach', 'искать|look for'],
          ['sich sehnen + nach', 'тосковать по|long for'], ['riechen + nach', 'пахнуть (чем-то)|smell of'],
          ['sich erkundigen + nach', 'осведомляться о|inquire about']]],
      ],
    },

    de_motion: {
      title: { ru: 'Немецкий: глаголы движения', en: 'German: verbs of motion', de: 'Deutsch: Verben der Bewegung' },
      data: [
        ['zu Fuß', 'пешком|on foot', [
          ['gehen', 'идти|walk'], ['laufen', 'бежать|run'], ['rennen', 'мчаться|race'], ['schlendern', 'прогуливаться|stroll'],
          ['spazieren gehen', 'гулять|go for a walk'], ['wandern', 'ходить в поход|hike'], ['schleichen', 'красться|sneak'],
          ['humpeln', 'хромать|limp']]],
        ['unterwegs', 'в пути, на транспорте|travelling', [
          ['fahren', 'ехать|drive, ride'], ['fliegen', 'лететь|fly'], ['reiten', 'ехать верхом|ride a horse'],
          ['radeln', 'ехать на велосипеде|cycle'], ['reisen', 'путешествовать|travel'], ['segeln', 'ходить под парусом|sail']]],
        ['im Wasser', 'в воде|in the water', [
          ['schwimmen', 'плыть|swim'], ['tauchen', 'нырять|dive'], ['treiben', 'дрейфовать|drift'],
          ['paddeln', 'грести (веслом)|paddle'], ['rudern', 'грести (на вёслах)|row']]],
        ['hoch und runter', 'вверх и вниз|up and down', [
          ['steigen', 'подниматься|climb, rise'], ['klettern', 'лезть, карабкаться|climb'], ['fallen', 'падать|fall'],
          ['springen', 'прыгать|jump'], ['stürzen', 'рухнуть|plunge'], ['sinken', 'опускаться, тонуть|sink']]],
        ['an- und abreisen', 'приезд и отъезд|arrivals and departures', [
          ['ankommen', 'прибывать|arrive'], ['abfahren', 'отправляться|depart'], ['einsteigen', 'садиться (в транспорт)|get on'],
          ['aussteigen', 'выходить (из транспорта)|get off'], ['umsteigen', 'пересаживаться|change trains'],
          ['weggehen', 'уходить|leave'], ['zurückkommen', 'возвращаться|come back']]],
        ['seltsam bewegt', 'необычное движение|odd ways to move', [
          ['kriechen', 'ползти|crawl'], ['schweben', 'парить|float'], ['gleiten', 'скользить|glide'],
          ['rollen', 'катиться|roll'], ['hüpfen', 'скакать|hop'], ['stolpern', 'спотыкаться|stumble']]],
      ],
    },

    de_fencing: {
      title: { ru: 'Немецкий: фехтование', en: 'German: fencing', de: 'Deutsch: Fechten' },
      data: [
        ['Waffen', 'оружие|weapons', [
          ['das Florett', 'рапира|foil'], ['der Degen', 'шпага|épée'], ['der Säbel', 'сабля|sabre'],
          ['die Klinge', 'клинок|blade'], ['die Spitze', 'остриё|point'], ['die Glocke', 'гарда|bell guard'], ['der Griff', 'рукоять|grip']]],
        ['Ausrüstung', 'снаряжение|equipment', [
          ['die Maske', 'маска|mask'], ['die Fechtjacke', 'фехтовальная куртка|fencing jacket'], ['der Handschuh', 'перчатка|glove'],
          ['die Elektroweste', 'электрокуртка|lamé'], ['die Fechthose', 'бриджи|breeches'],
          ['die Unterziehweste', 'плассон|underarm protector'], ['die Fechtschuhe', 'фехтовальная обувь|fencing shoes']]],
        ['Angriffsarten', 'виды атак|kinds of attack', [
          ['der Ausfall', 'выпад|lunge'], ['der Stoß', 'укол|thrust'], ['der Hieb', 'рубящий удар|cut'],
          ['die Finte', 'финт|feint'], ['die Flèche', 'флеш|flèche'], ['der Stoppstoß', 'укол в темп|stop hit']]],
        ['Verteidigung', 'защита|defence', [
          ['ausweichen', 'уклоняться|dodge'], ['die Kreisparade', 'круговая защита|circular parry'],
          ['die Deckung', 'прикрытие|cover'], ['die Bindung', 'связка (клинков)|bind'], ['zurückweichen', 'отступать|give ground']]],
        ['Fußarbeit', 'работа ног|footwork', [
          ['die Fechtstellung', 'боевая стойка|on guard position'], ['der Vorwärtsschritt', 'шаг вперёд|step forward'],
          ['der Rückwärtsschritt', 'шаг назад|step back'], ['der Sprung', 'скачок|jump'], ['die Mensur', 'дистанция|fencing distance'],
          ['die Fechtbahn', 'дорожка|piste']]],
        ['Fechtphrase', 'фехтовальная фраза|a fencing phrase', [
          ['der Angriff', 'атака|attack'], ['die Parade', 'защита|parry'], ['die Riposte', 'ответ|riposte'],
          ['die Konterriposte', 'контрответ|counter-riposte']], 'seq'],
        ['das Gefecht', 'бой|the bout', [
          ['der Treffer', 'укол (попадание)|hit'], ['der Kampfrichter', 'судья|referee'], ['das Vorrecht', 'приоритет|right of way'],
          ['die Trefferfläche', 'поражаемая поверхность|target area'], ['Allez!', 'Начали!|Fence!'], ['Halt!', 'Стоп!|Halt!']]],
      ],
    },

    de_lit: {
      title: { ru: 'Немецкий: литература', en: 'German: literature', de: 'Deutsch: Literatur' },
      data: [
        ['Gattungen', 'жанры|genres', [
          ['der Roman', 'роман|novel'], ['die Erzählung', 'повесть, рассказ|tale'], ['die Novelle', 'новелла|novella'],
          ['das Gedicht', 'стихотворение|poem'], ['das Drama', 'драма|drama'], ['die Fabel', 'басня|fable'],
          ['das Märchen', 'сказка|fairy tale'], ['die Kurzgeschichte', 'короткий рассказ|short story']]],
        ['Menschen', 'люди|people', [
          ['der Schriftsteller', 'писатель|writer'], ['der Dichter', 'поэт|poet'], ['der Leser', 'читатель|reader'],
          ['der Erzähler', 'рассказчик|narrator'], ['der Held', 'герой|hero'], ['die Figur', 'персонаж|character'],
          ['der Lektor', 'редактор|editor'], ['der Kritiker', 'критик|critic']]],
        ['im Buch', 'в книге|in the book', [
          ['das Kapitel', 'глава|chapter'], ['die Seite', 'страница|page'], ['der Absatz', 'абзац|paragraph'],
          ['die Strophe', 'строфа|stanza'], ['der Vers', 'стих (строка)|line of verse'], ['das Vorwort', 'предисловие|preface'],
          ['der Titel', 'заглавие|title'], ['das Inhaltsverzeichnis', 'оглавление|table of contents']]],
        ['die Handlung', 'сюжет|the plot', [
          ['der Konflikt', 'конфликт|conflict'], ['die Wende', 'поворот|twist'], ['der Schauplatz', 'место действия|setting'],
          ['die Rückblende', 'ретроспекция|flashback'], ['das Motiv', 'мотив|motif'], ['das Ende', 'конец, развязка|ending']]],
        ['Bau des Dramas', 'строение драмы|structure of a drama', [
          ['die Exposition', 'экспозиция|exposition'], ['die steigende Handlung', 'нарастание действия|rising action'],
          ['der Höhepunkt', 'кульминация|climax'], ['die Katastrophe', 'катастрофа (развязка)|catastrophe']], 'seq'],
        ['Stilmittel', 'художественные приёмы|literary devices', [
          ['die Metapher', 'метафора|metaphor'], ['der Vergleich', 'сравнение|simile'], ['der Reim', 'рифма|rhyme'],
          ['die Ironie', 'ирония|irony'], ['das Symbol', 'символ|symbol'], ['die Allegorie', 'аллегория|allegory'],
          ['die Personifikation', 'олицетворение|personification'], ['die Alliteration', 'аллитерация|alliteration']]],
        ['Verben', 'глаголы|verbs', [
          ['schreiben', 'писать|write'], ['lesen', 'читать|read'], ['veröffentlichen', 'публиковать|publish'],
          ['übersetzen', 'переводить|translate'], ['erzählen', 'рассказывать|tell'], ['dichten', 'сочинять стихи|write poetry'],
          ['zitieren', 'цитировать|quote'], ['rezensieren', 'рецензировать|review']]],
      ],
    },

    de_verbs: {
      title: { ru: 'Немецкий: главные глаголы на каждый день', en: 'German: everyday verbs you need', de: 'Deutsch: wichtige Alltagsverben' },
      data: [
        ['Alltag', 'быт|daily routine', [
          ['aufstehen', 'вставать|get up'], ['frühstücken', 'завтракать|have breakfast'], ['duschen', 'принимать душ|shower'],
          ['kochen', 'готовить|cook'], ['putzen', 'убирать|clean'], ['waschen', 'мыть, стирать|wash'],
          ['einkaufen', 'делать покупки|go shopping'], ['schlafen', 'спать|sleep']]],
        ['reden', 'общение|talking', [
          ['sagen', 'сказать|say'], ['sprechen', 'говорить|speak'], ['fragen', 'спрашивать|ask'], ['antworten', 'отвечать|answer'],
          ['erklären', 'объяснять|explain'], ['erzählen', 'рассказывать|tell'], ['rufen', 'звать|call'], ['anrufen', 'звонить|phone']]],
        ['denken und fühlen', 'думать и чувствовать|thinking and feeling', [
          ['wissen', 'знать (факт)|know a fact'], ['kennen', 'знать (быть знакомым)|be familiar with'], ['glauben', 'думать, верить|believe'],
          ['verstehen', 'понимать|understand'], ['vergessen', 'забывать|forget'], ['hoffen', 'надеяться|hope'],
          ['mögen', 'любить, нравиться|like'], ['brauchen', 'нуждаться|need']]],
        ['haben und geben', 'иметь и давать|having and giving', [
          ['haben', 'иметь|have'], ['geben', 'давать|give'], ['nehmen', 'брать|take'], ['bringen', 'приносить|bring'],
          ['holen', 'сходить за|fetch'], ['kaufen', 'покупать|buy'], ['bezahlen', 'платить|pay'], ['leihen', 'одалживать|lend']]],
        ['Modalverben', 'модальные глаголы|modal verbs', [
          ['können', 'мочь, уметь|can'], ['müssen', 'быть должным|must'], ['wollen', 'хотеть|want'],
          ['sollen', 'следует|should'], ['dürfen', 'иметь право|may'], ['möchten', 'хотел бы|would like']]],
        ['tun', 'делать|doing', [
          ['machen', 'делать|make, do'], ['arbeiten', 'работать|work'], ['helfen', 'помогать|help'], ['versuchen', 'пытаться|try'],
          ['beginnen', 'начинать|begin'], ['aufhören', 'прекращать|stop'], ['benutzen', 'пользоваться|use'], ['finden', 'находить|find']]],
        ['die Sinne', 'чувства|the senses', [
          ['sehen', 'видеть|see'], ['schauen', 'смотреть|look'], ['hören', 'слышать|hear'], ['zuhören', 'слушать|listen'],
          ['riechen', 'нюхать, пахнуть|smell'], ['schmecken', 'пробовать на вкус|taste'], ['fühlen', 'чувствовать|feel'],
          ['bemerken', 'замечать|notice']]],
      ],
    },

    de_phrases: {
      title: { ru: 'Немецкий: простые фразы на каждый день', en: 'German: simple everyday phrases', de: 'Deutsch: einfache Alltagssätze' },
      data: [
        ['Grüße im Laufe des Tages', 'приветствия в течение дня|greetings through the day', [
          ['Guten Morgen!', 'Доброе утро!|Good morning!'], ['Guten Tag!', 'Добрый день!|Good afternoon!'],
          ['Guten Abend!', 'Добрый вечер!|Good evening!'], ['Gute Nacht!', 'Спокойной ночи!|Good night!']], 'seq'],
        ['Hallo und Tschüss', 'привет и пока|hello and goodbye', [
          ['Hallo!', 'Привет!|Hello!'], ['Wie geht’s?', 'Как дела?|How are you?'], ['Bis bald!', 'До скорого!|See you soon!'],
          ['Tschüss!', 'Пока!|Bye!'], ['Schönen Tag!', 'Хорошего дня!|Have a nice day!'], ['Bis morgen!', 'До завтра!|See you tomorrow!']]],
        ['höflich', 'вежливо|politely', [
          ['Bitte.', 'Пожалуйста.|Please.'], ['Danke schön!', 'Большое спасибо!|Thank you!'], ['Entschuldigung!', 'Извините!|Excuse me!'],
          ['Gern geschehen.', 'Не за что.|You’re welcome.'], ['Es tut mir leid.', 'Мне жаль.|I’m sorry.'], ['Gesundheit!', 'Будьте здоровы!|Bless you!']]],
        ['nicht verstanden', 'не понял|didn’t get it', [
          ['Wie bitte?', 'Простите, что?|Pardon?'], ['Ich verstehe nicht.', 'Я не понимаю.|I don’t understand.'],
          ['Noch einmal, bitte.', 'Ещё раз, пожалуйста.|Once more, please.'], ['Langsamer, bitte.', 'Помедленнее, пожалуйста.|Slower, please.'],
          ['Was heißt das?', 'Что это значит?|What does that mean?'], ['Ich weiß nicht.', 'Я не знаю.|I don’t know.']]],
        ['im Café und im Laden', 'в кафе и в магазине|in a café or shop', [
          ['Die Rechnung, bitte.', 'Счёт, пожалуйста.|The bill, please.'], ['Was kostet das?', 'Сколько это стоит?|How much is it?'],
          ['Ich hätte gern …', 'Я бы хотел…|I’d like …'], ['Mit Karte, bitte.', 'Картой, пожалуйста.|By card, please.'],
          ['Zum Mitnehmen.', 'С собой.|To take away.'], ['Stimmt so.', 'Сдачи не надо.|Keep the change.']]],
        ['unterwegs', 'в пути|on the way', [
          ['Wo ist …?', 'Где находится…?|Where is …?'], ['Geradeaus.', 'Прямо.|Straight on.'], ['Links.', 'Налево.|Left.'],
          ['Rechts.', 'Направо.|Right.'], ['Wie weit ist es?', 'Это далеко?|How far is it?'], ['Ich habe mich verlaufen.', 'Я заблудился.|I’m lost.']]],
        ['Reaktionen', 'реакции|reactions', [
          ['Super!', 'Отлично!|Great!'], ['Schade.', 'Жаль.|Pity.'], ['Na klar!', 'Конечно!|Sure!'], ['Keine Ahnung.', 'Понятия не имею.|No idea.'],
          ['Das stimmt.', 'Это верно.|That’s right.'], ['Echt?', 'Правда?|Really?'], ['Macht nichts.', 'Ничего страшного.|Never mind.']]],
      ],
    },

    de_flowers: {
      title: { ru: 'Немецкий: цветы', en: 'German: flowers', de: 'Deutsch: Blumen' },
      data: [
        ['Frühlingsblumen', 'весенние цветы|spring flowers', [
          ['die Tulpe', 'тюльпан|tulip'], ['die Narzisse', 'нарцисс|daffodil'], ['das Schneeglöckchen', 'подснежник|snowdrop'],
          ['der Krokus', 'крокус|crocus'], ['die Hyazinthe', 'гиацинт|hyacinth'], ['das Maiglöckchen', 'ландыш|lily of the valley'],
          ['das Veilchen', 'фиалка|violet']]],
        ['im Garten', 'в саду|in the garden', [
          ['die Rose', 'роза|rose'], ['die Lilie', 'лилия|lily'], ['die Sonnenblume', 'подсолнух|sunflower'],
          ['die Pfingstrose', 'пион|peony'], ['die Dahlie', 'георгин|dahlia'], ['die Nelke', 'гвоздика|carnation'],
          ['der Lavendel', 'лаванда|lavender']]],
        ['auf der Wiese', 'на лугу|in the meadow', [
          ['das Gänseblümchen', 'маргаритка|daisy'], ['die Kamille', 'ромашка|chamomile'], ['die Kornblume', 'василёк|cornflower'],
          ['der Mohn', 'мак|poppy'], ['der Löwenzahn', 'одуванчик|dandelion'], ['die Glockenblume', 'колокольчик|bellflower'],
          ['der Klee', 'клевер|clover']]],
        ['Herbst und Winter', 'осень и зима|autumn and winter', [
          ['die Aster', 'астра|aster'], ['die Chrysantheme', 'хризантема|chrysanthemum'], ['das Heidekraut', 'вереск|heather'],
          ['die Christrose', 'морозник|Christmas rose'], ['der Weihnachtsstern', 'пуансеттия|poinsettia'],
          ['die Herbstzeitlose', 'безвременник|autumn crocus']]],
        ['auf der Fensterbank', 'на подоконнике|on the windowsill', [
          ['die Orchidee', 'орхидея|orchid'], ['das Alpenveilchen', 'цикламен|cyclamen'], ['die Geranie', 'герань|geranium'],
          ['das Usambaraveilchen', 'узамбарская фиалка|African violet'], ['die Begonie', 'бегония|begonia'],
          ['die Amaryllis', 'амариллис|amaryllis']]],
        ['vom Samen zur Blüte', 'от семени к цветку|from seed to bloom', [
          ['der Samen', 'семя|seed'], ['der Keim', 'росток|sprout'], ['die Knospe', 'бутон|bud'], ['die Blüte', 'цветок, цветение|bloom']], 'seq'],
        ['Teile und Dinge', 'части и прочее|parts and more', [
          ['das Blütenblatt', 'лепесток|petal'], ['der Stiel', 'стебель|stem'], ['der Pollen', 'пыльца|pollen'],
          ['der Duft', 'аромат|scent'], ['der Dorn', 'шип|thorn'], ['der Strauß', 'букет|bouquet'], ['die Vase', 'ваза|vase']]],
      ],
    },

    de_plants: {
      title: { ru: 'Немецкий: деревья, травы и другие растения', en: 'German: trees, herbs and other plants', de: 'Deutsch: Bäume, Kräuter und andere Pflanzen' },
      data: [
        ['Laubbäume', 'лиственные деревья|broadleaf trees', [
          ['die Eiche', 'дуб|oak'], ['die Birke', 'берёза|birch'], ['die Buche', 'бук|beech'], ['die Linde', 'липа|lime tree'],
          ['der Ahorn', 'клён|maple'], ['die Kastanie', 'каштан|chestnut'], ['die Weide', 'ива|willow'], ['die Esche', 'ясень|ash']]],
        ['Nadelbäume', 'хвойные|conifers', [
          ['die Tanne', 'пихта|fir'], ['die Fichte', 'ель|spruce'], ['die Kiefer', 'сосна|pine'], ['die Lärche', 'лиственница|larch'],
          ['die Eibe', 'тис|yew'], ['der Wacholder', 'можжевельник|juniper']]],
        ['Sträucher', 'кустарники|shrubs', [
          ['der Holunder', 'бузина|elder'], ['der Flieder', 'сирень|lilac'], ['die Hasel', 'орешник|hazel'],
          ['der Weißdorn', 'боярышник|hawthorn'], ['die Brombeere', 'ежевика|blackberry'], ['die Himbeere', 'малина|raspberry'],
          ['die Johannisbeere', 'смородина|currant']]],
        ['Kräuter', 'пряные травы|herbs', [
          ['die Petersilie', 'петрушка|parsley'], ['der Dill', 'укроп|dill'], ['das Basilikum', 'базилик|basil'], ['die Minze', 'мята|mint'],
          ['der Thymian', 'тимьян|thyme'], ['der Rosmarin', 'розмарин|rosemary'], ['der Schnittlauch', 'шнитт-лук|chives'],
          ['der Salbei', 'шалфей|sage']]],
        ['Wald und Ufer', 'лес и берег|woods and shore', [
          ['das Moos', 'мох|moss'], ['der Farn', 'папоротник|fern'], ['das Gras', 'трава|grass'], ['das Schilf', 'тростник|reed'],
          ['die Brennnessel', 'крапива|nettle'], ['der Efeu', 'плющ|ivy'], ['die Mistel', 'омела|mistletoe']]],
        ['Teile der Pflanze', 'части растения|parts of a plant', [
          ['die Wurzel', 'корень|root'], ['der Stamm', 'ствол|trunk'], ['der Ast', 'сук|branch'], ['der Zweig', 'ветка|twig'],
          ['das Blatt', 'лист|leaf'], ['die Rinde', 'кора|bark'], ['die Frucht', 'плод|fruit']]],
        ['das Leben eines Baumes', 'жизнь дерева|the life of a tree', [
          ['der Samen', 'семя|seed'], ['der Keimling', 'проросток|seedling'], ['der Setzling', 'саженец|sapling'],
          ['der Baum', 'дерево|tree']], 'seq'],
      ],
    },

    de_prefix: {
      title: { ru: 'Немецкий: глаголы с приставками', en: 'German: verbs with prefixes', de: 'Deutsch: Verben mit Vorsilben' },
      data: [
        ['kommen', 'приходить|come', [
          ['ankommen', 'прибывать|arrive'], ['bekommen', 'получать|get'], ['mitkommen', 'идти вместе|come along'],
          ['zurückkommen', 'возвращаться|come back'], ['vorkommen', 'встречаться, случаться|occur'], ['umkommen', 'погибать|perish'],
          ['auskommen', 'обходиться, ладить|get by, get on']]],
        ['stehen', 'стоять|stand', [
          ['aufstehen', 'вставать|get up'], ['verstehen', 'понимать|understand'], ['bestehen', 'сдать (экзамен); состоять|pass; consist'],
          ['entstehen', 'возникать|arise'], ['gestehen', 'признаваться|confess'], ['widerstehen', 'противостоять|resist'],
          ['zustehen', 'полагаться (по праву)|be entitled to']]],
        ['gehen', 'идти|go', [
          ['ausgehen', 'выходить (развлечься)|go out'], ['vergehen', 'проходить (о времени)|pass'], ['untergehen', 'тонуть; заходить (о солнце)|sink; set'],
          ['begehen', 'совершать|commit'], ['eingehen', 'вянуть; принимать (условия)|wither; agree to'], ['weitergehen', 'продолжаться|go on'],
          ['zugehen', 'подходить; происходить|approach; happen']]],
        ['nehmen', 'брать|take', [
          ['annehmen', 'принимать; предполагать|accept; assume'], ['aufnehmen', 'записывать; принимать|record; admit'],
          ['abnehmen', 'худеть; снимать|lose weight; take off'], ['zunehmen', 'поправляться; расти|gain weight; increase'],
          ['übernehmen', 'брать на себя|take over'], ['unternehmen', 'предпринимать|undertake'], ['teilnehmen', 'участвовать|take part'],
          ['vernehmen', 'допрашивать|interrogate']]],
        ['halten', 'держать|hold', [
          ['aufhalten', 'задерживать|hold up'], ['behalten', 'оставлять себе|keep'], ['erhalten', 'получать|receive'],
          ['enthalten', 'содержать|contain'], ['unterhalten', 'развлекать; содержать|entertain; maintain'], ['anhalten', 'останавливать(ся)|stop'],
          ['aushalten', 'выдерживать|endure'], ['sich verhalten', 'вести себя|behave']]],
        ['fallen', 'падать|fall', [
          ['auffallen', 'бросаться в глаза|stand out'], ['einfallen', 'приходить в голову|occur to'], ['gefallen', 'нравиться|please'],
          ['ausfallen', 'отменяться|be cancelled'], ['zerfallen', 'распадаться|fall apart'], ['überfallen', 'нападать|attack'],
          ['hinfallen', 'падать (на землю)|fall down']]],
        ['schreiben', 'писать|write', [
          ['aufschreiben', 'записывать|write down'], ['beschreiben', 'описывать|describe'], ['unterschreiben', 'подписывать|sign'],
          ['verschreiben', 'прописывать (лекарство)|prescribe'], ['abschreiben', 'списывать|copy'], ['umschreiben', 'переписывать|rewrite'],
          ['vorschreiben', 'предписывать|dictate, require']]],
        ['sprechen', 'говорить|speak', [
          ['versprechen', 'обещать|promise'], ['besprechen', 'обсуждать|discuss'], ['widersprechen', 'возражать|contradict'],
          ['aussprechen', 'произносить|pronounce'], ['ansprechen', 'заговаривать с|address'], ['entsprechen', 'соответствовать|correspond']]],
      ],
    },
  };

  Object.keys(DECKS).forEach((id) => window.LinguaDeck.addSamples(id, { learn: 'de', ...DECKS[id] }));
})();
